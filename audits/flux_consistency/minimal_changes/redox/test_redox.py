"""Test minimal changes to the duplicate peroxisomal C10 oxidase equations in memory."""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, hstack

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "phenotypes"))
from audit_phenotypes import GLUCOSE, Network


OXIDASE = "FAOXC101C102x"
ACCEPTOR_FREE = "HMR_3321"
FLAVIN = "RE1519X"
VARIANTS = {
    "original": {},
    "remove_HMR_3321": {ACCEPTOR_FREE: (0, 0)},
    "remove_RE1519X": {FLAVIN: (0, 0)},
    "forward_only_RE1519X": {FLAVIN: (0, 1000)},
    "remove_both_alternates": {ACCEPTOR_FREE: (0, 0), FLAVIN: (0, 0)},
}
PROBES = {
    "electron_supply": {"fad_x": -1, "h_x": -2, "fadh2_x": 1},
    "acyl_substrate": {"dece4coa_x": 1},
    "acyl_product": {"dec24dicoa_x": -1},
    "oxygen": {"o2_x": 1},
    "peroxide": {"h2o2_x": -1},
    "protons": {"h_x": -1},
    "oxidized_flavin": {"fad_x": 1},
    "reduced_flavin": {"fadh2_x": -1},
}


def solve(matrix, bounds, target):
    cost = np.zeros(len(bounds))
    cost[target] = -1
    sol = linprog(cost, A_eq=matrix, b_eq=np.zeros(matrix.shape[0]), bounds=bounds, method="highs")
    assert sol.success, sol.message
    residual = np.max(np.abs(matrix @ sol.x))
    assert residual < 1e-7
    return sol.x, residual


def run():
    n = Network()
    ids = n.idx.copy()
    for rid in PROBES:
        ids[rid] = len(ids)
    entries = [(n.mets[m], j, v) for j, eq in enumerate(PROBES.values()) for m, v in eq.items()]
    i, j, value = zip(*entries)
    probe_matrix = coo_matrix((value, (i, j)), shape=(len(n.mets), len(PROBES)))
    matrix = hstack((n.s, probe_matrix), format="csr")
    sealed = n.bounds.copy()
    sealed[list(n.boundaries), :] = 0

    def extend(native, allowances):
        bounds = np.vstack((native, np.zeros((len(PROBES), 2))))
        for rid, pair in allowances.items():
            bounds[ids[rid]] = pair
        return bounds

    oxidation_only = {"EX_glc_e": (-10, 0), "EX_co2_e": (0, 1000),
                      "EX_h_e": (-1000, 1000), "EX_h2o_e": (-1000, 1000)}
    aerobic = n.medium(GLUCOSE)
    anaerobic = aerobic.copy()
    anaerobic[ids["EX_o2_e"]] = 0
    assays = {
        "anoxic_full_oxidation": ("ATPM", extend(sealed, oxidation_only)),
        "sealed_ATPM": ("ATPM", extend(sealed, {})),
        "sealed_peroxisomal_FADH2_supply": ("electron_supply", extend(sealed, {"electron_supply": (0, 1000)})),
        "aerobic_glucose_ATPM": ("ATPM", extend(aerobic, {})),
        "anaerobic_glucose_with_fermentation_ATPM": ("ATPM", extend(anaerobic, {})),
    }
    # Isolate only the three annotations for this exact substrate pair. Unit
    # substrate input bounds net conversion. Each row opens separate reagents.
    local = np.zeros_like(n.bounds)
    for rid in (OXIDASE, ACCEPTOR_FREE, FLAVIN):
        local[ids[rid]] = n.bounds[ids[rid]]
    for label, allowed in {
        "no_acceptor": ["protons"],
        "free_FAD_no_O2": ["protons", "oxidized_flavin", "reduced_flavin"],
        "oxygen_only": ["oxygen", "peroxide"],
    }.items():
        openings = {rid: (0, 1000) for rid in allowed}
        openings.update(acyl_substrate=(0, 1), acyl_product=(0, 1))
        assays["isolated_C10_oxidation_" + label] = ("acyl_product", extend(local, openings))
    rows = []
    for variant, edits in VARIANTS.items():
        for name, (target, base) in assays.items():
            bounds = base.copy()
            for rid, pair in edits.items():
                bounds[ids[rid]] = pair
            vals, residual = solve(matrix, bounds, ids[target])
            rows.append({"variant": variant, "assay": name, "objective": target,
                         "maximum": round(vals[ids[target]], 9), "max_abs_residual": f"{residual:.4g}",
                         **{rid: round(vals[ids[rid]], 9) for rid in (OXIDASE, ACCEPTOR_FREE, FLAVIN)}})
    with (HERE / "results.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    run()
