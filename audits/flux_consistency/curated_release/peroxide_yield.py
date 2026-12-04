"""Compare peroxide capacity on defined donors before and after the UNK2 / ARTFR13 curation."""
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
for folder in ("conditions", "reconstruction"):
    sys.path.insert(0, str(HERE.parent / folder))
from audit_conditions import ROOT, read_model, solve, write_table
from workbook import WorkbookNetwork, pruning_groups, stoichiometry

GENERIC = "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"
PREVIOUS = "fbe8da8923aefffd0ec7624be08fd08e4607d339"
ORIGINAL = "74ce1d3d6d711088d108e3184d20cbdcb8bac8a5"
AFTER_TRANSAMINATION = "aecffb4d48b5e1724ff52eadcf9fe3f26eeacdf2"
TRANSAMINATION = stoichiometry("2kmb_c + gln_L_c --> HC00591_c + met_L_c")
TOL = 1e-6
# Electron pairs released on complete oxidation. A saturated fatty acid with n carbons yields 3n−2.
DONORS = {"none": 0, "EX_glc_e": 12, "EX_ac_e": 4, "EX_ttdca_e": 40,
          "EX_hdca_e": 46, "EX_ocdca_e": 52, "EX_hexc_e": 76}
ORIGINAL_DONORS = {k: DONORS[k] for k in ("EX_glc_e", "EX_hexc_e")}


def measure(label, intervention, ids, matrix, base, boundary, donors, blocked=(), *, check_ceiling=False):
    medium = base.copy()
    medium[boundary] = (0, 0)
    for rid in ("EX_h_e", "EX_o2_e", "EX_h2o_e"):
        medium[ids[rid]] = (-1000, 1000)
    for rid in ("EX_co2_e", "EX_hco3_e", "EX_h2o2_e"):
        medium[ids[rid]] = (0, 1000)
    medium[ids["ATPM"], 0] = 0
    for rid in blocked:
        medium[ids[rid]] = (0, 0)
    results = []
    for donor, ceiling in donors.items():
        bounds = medium.copy()
        if donor != "none":
            bounds[ids[donor]] = (-1, 0)
        opt = solve(matrix, bounds, ids["EX_h2o2_e"])
        if not opt.success:
            raise RuntimeError(f"{label}, {intervention}, {donor}: {opt.message}")
        residual = np.max(np.abs(matrix @ opt.x))
        if max(residual, np.max(bounds[:, 0] - opt.x), np.max(opt.x - bounds[:, 1])) > 1e-7:
            raise ValueError(f"Invalid solution for {label}, {intervention}, {donor}")
        uptake = 0.0 if donor == "none" else -opt.x[ids[donor]]
        flux = opt.x[ids["EX_h2o2_e"]]
        if check_ceiling:
            assert -TOL <= flux <= ceiling * uptake + TOL, (label, donor, flux, uptake, ceiling)
            if donor != "none":
                assert flux > TOL, (label, donor, "positive control")
        results.append(dict(network=label, intervention=intervention, donor=donor,
                            uptake=f"{uptake:.9g}", complete_oxidation_electron_pairs=ceiling,
                            maximum_H2O2=f"{flux:.9g}" if abs(flux) > 1e-9 else "0"))
    return results


def previous_release(revision, path):
    path.write_bytes(subprocess.check_output(["git", "show", f"{revision}:{GENERIC}"], cwd=ROOT))
    ids, matrix, bounds, _ = read_model(path)
    return ids, matrix, bounds, np.asarray(matrix.getnnz(axis=0) == 1)


def archived_results(revision, filename):
    table = (HERE / filename).relative_to(ROOT)
    saved = subprocess.check_output(["git", "show", f"{revision}:{table}"], cwd=ROOT, text=True)
    return list(csv.DictReader(saved.splitlines(), delimiter="\t"))


def main():
    with TemporaryDirectory() as folder:
        path = Path(folder) / "generic.json"
        ids, matrix, bounds, boundary = previous_release(ORIGINAL, path)
        rows = measure("74ce1d3_generic", "two_donor_free_routes_closed", ids, matrix, bounds, boundary,
                       ORIGINAL_DONORS, ("ACOAD183n3p", "HMR_3316"))
        ids, matrix, bounds, boundary = previous_release(PREVIOUS, path)
        mi = {m["id"]: i for i, m in enumerate(json.loads(path.read_bytes())["metabolites"])}
        candidate = matrix.tolil()
        candidate[:, ids["UNK2"]] = 0
        for met, coef in TRANSAMINATION.items():
            candidate[mi[met], ids["UNK2"]] = float(coef)
        candidate = candidate.tocsc()
        for intervention, chemistry, blocked in (("baseline", matrix, ()),
                                                 ("balanced_UNK2_only", candidate, ()),
                                                 ("ARTFR13_closed_only", matrix, ("ARTFR13",)),
                                                 ("both_edits", candidate, ("ARTFR13",))):
            rows.extend(measure("fbe8da8_generic", intervention, ids, chemistry, bounds, boundary,
                                ORIGINAL_DONORS, blocked))
        ids, matrix, bounds, boundary = previous_release(AFTER_TRANSAMINATION, path)
        post_edit = measure("aecffb4_generic", "baseline", ids, matrix, bounds, boundary,
                            DONORS, check_ceiling=True)
    historical_maxima = {r["donor"]: float(r["maximum_H2O2"]) for r in post_edit}
    for r in rows:
        if r["intervention"] == "both_edits":
            assert abs(float(r["maximum_H2O2"]) - historical_maxima[r["donor"]]) < TOL, r
    rows.extend(post_edit)
    for r in archived_results(AFTER_TRANSAMINATION, "peroxide_yield.tsv"):
        if r["network"] in {"curated_workbook", "cho_generic", "cho_prod_generic"}:
            assert abs(float(r["maximum_H2O2"]) - historical_maxima[r["donor"]]) < TOL, r
            if r["network"] != "cho_generic":
                rows.append({**r, "network": f"aecffb4_{r['network']}_recorded"})

    net = WorkbookNetwork()
    assert net.reactions["UNK2"]["metabolites"] == TRANSAMINATION and "ARTFR13" not in net.ri
    bounds = np.column_stack((net.lower, net.upper))
    for rid in pruning_groups():
        bounds[net.ri[rid]] = (0, 0)
    current = measure("curated_workbook", "baseline", net.ri, net.S, bounds, net.boundary, DONORS, check_ceiling=True)
    rows.extend(current)
    expected = {r["donor"]: float(r["maximum_H2O2"]) for r in current}
    for suffix in ("cho_generic", "cho_prod_generic"):
        path = ROOT / "iCHO3K/Model" / f"iCHO3K_{suffix}_unblocked.json"
        ids, matrix, bounds, _ = read_model(path)
        boundary = np.asarray(matrix.getnnz(axis=0) == 1)
        released = measure(suffix, "baseline", ids, matrix, bounds, boundary, DONORS, check_ceiling=True)
        for r in released:
            assert abs(float(r["maximum_H2O2"]) - expected[r["donor"]]) < TOL
        rows.extend(released)
    write_table(HERE / "peroxide_yield.tsv", rows)


if __name__ == "__main__":
    main()
