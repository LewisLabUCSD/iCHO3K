"""Reproduce single-substrate peroxide yields and in-memory interventions.

The historical comparison reads the generic JSON from the pinned Git revision.
No model or workbook files are modified.
"""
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

BASELINE = "74ce1d3d6d711088d108e3184d20cbdcb8bac8a5"
GENERIC = "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"


def measure(label, ids, base, boundary, interventions):
    base = base.copy()
    base[boundary] = (0, 0)
    for rid in ("EX_h_e", "EX_o2_e", "EX_h2o_e"):
        base[ids[rid]] = (-1000, 1000)
    for rid in ("EX_co2_e", "EX_hco3_e", "EX_h2o2_e"):
        base[ids[rid]] = (0, 1000)
    base[ids["ATPM"], 0] = 0
    results = []
    for scenario, target_matrix, blocked in interventions:
        for donor, ceiling in (("EX_glc_e", 12), ("EX_hexc_e", 76)):
            bounds = base.copy()
            bounds[ids[donor]] = (-1, 0)
            for rid in blocked:
                bounds[ids[rid]] = (0, 0)
            opt = solve(target_matrix, bounds, ids["EX_h2o2_e"])
            if not opt.success:
                raise RuntimeError(f"{label}, {scenario}, {donor}: {opt.message}")
            residual = np.max(np.abs(target_matrix @ opt.x))
            if max(residual, np.max(bounds[:, 0] - opt.x), np.max(opt.x - bounds[:, 1])) > 1e-7:
                raise ValueError(f"Invalid solution for {label}, {scenario}, {donor}")
            results.append(dict(network=label, intervention=scenario, donor=donor,
                                uptake=f"{-opt.x[ids[donor]]:.9g}",
                                complete_oxidation_electron_pairs=ceiling,
                                maximum_H2O2=f"{opt.x[ids['EX_h2o2_e']]:.9g}"))
    return results


def main():
    with TemporaryDirectory() as folder:
        path = Path(folder) / "baseline.json"
        path.write_bytes(subprocess.check_output(["git", "show", f"{BASELINE}:{GENERIC}"], cwd=ROOT))
        ids, matrix, bounds, _ = read_model(path)
    boundary = np.asarray(matrix.getnnz(axis=0) == 1)
    # Compare equivalent donor-dependent capacity after blocking the two historical bypasses.
    for rid in ("ACOAD183n3p", "HMR_3316"):
        bounds[ids[rid]] = (0, 0)
    rows = measure("74ce1d3_generic_two_bypasses_closed", ids, bounds, boundary,
                   [("baseline", matrix, ()), ("UNK2_closed", matrix, ("UNK2",))])

    net = WorkbookNetwork()
    bounds = np.column_stack((net.lower, net.upper))
    for rid in pruning_groups():
        bounds[net.ri[rid]] = (0, 0)
    # Test the glutamine transamination candidate in memory only.
    candidate = net.S.tolil()
    column = net.ri["UNK2"]
    candidate[:, column] = 0
    for met, coef in stoichiometry("2kmb_c + gln_L_c --> HC00591_c + met_L_c").items():
        candidate[net.mi[met], column] = float(coef)
    r_group = [r for r in net.rid if net.reactions[r]["subsystem"] == "R GROUP SYNTHESIS"]
    rows += measure("curated_workbook", net.ri, bounds, net.boundary, [
        ("baseline", net.S, ()), ("UNK2_closed", net.S, ("UNK2",)),
        ("UNK2_transamination_candidate", candidate.tocsc(), ()),
        ("UNK2_and_ARTFR13_closed", net.S, ("UNK2", "ARTFR13")),
        ("UNK2_and_R_group_synthesis_closed", net.S, ["UNK2", *r_group]),
    ])
    expected = {r["donor"]: float(r["maximum_H2O2"]) for r in rows
                if r["network"] == "curated_workbook" and r["intervention"] == "baseline"}
    for suffix in ("cho_generic", "cho_prod_generic"):
        path = ROOT / "iCHO3K/Model" / f"iCHO3K_{suffix}_unblocked.json"
        ids, matrix, bounds, _ = read_model(path)
        boundary = np.asarray(matrix.getnnz(axis=0) == 1)
        released = measure(suffix, ids, bounds, boundary, [("baseline", matrix, ())])
        for record in released:
            assert abs(float(record["maximum_H2O2"]) - expected[record["donor"]]) < 1e-6
        rows.extend(released)
    write_table(HERE / "peroxide_yield.tsv", rows)


if __name__ == "__main__":
    main()
