"""Test omega-3 peroxide yields and a route-limited C14-to-lipid positive control."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, hstack

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "conditions"))
from audit_conditions import ROOT, read_model, solve, write_table

# Pairs of electrons available from complete oxidation of one free fatty acid:
# a chain with n carbons and d double bonds supplies 3*n - 2 - d pairs.
FEEDS = {"lnlnca": (18, 3), "strdnc": (18, 4), "tmndnc": (20, 5), "clpnd": (22, 5),
         "crvnc": (22, 6), "tetpent3": (24, 5), "tethex3": (24, 6)}


def maximize(matrix, bounds, objective):
    sol = solve(matrix, bounds, objective)
    if not sol.success:
        raise RuntimeError(sol.message)
    if max(np.abs(matrix @ sol.x).max(), (bounds[:, 0] - sol.x).max(),
           (sol.x - bounds[:, 1]).max()) > 1e-7:
        raise ValueError("LP solution violates stoichiometry or bounds")
    return sol.x


def c14_routing(model, ids, matrix, strict):
    # Isolate the extracellular C14 / cytosolic C14-CoA / C16-CoA / class-1 chain.
    # Glucose supplies energy, malonyl-CoA and NADPH. A hydrolytic test drain
    # removes a C16-equivalent free fatty acid while recycling the attached CoA.
    allowed = {"EX_ttdca_e", "TTDCAFATPc", "FAS160COA", "ARTFR11"}
    tracked = {"ttdca_e", "tdcoa_c", "pmtcoa_c", "R1coa_cho_c"}
    bounds = strict.copy()
    for r in model["reactions"]:
        if r["id"] not in allowed and tracked.intersection(r["metabolites"]):
            bounds[ids[r["id"]]] = 0
    bounds[ids["EX_glc_e"]] = (-10, 0)
    for rid in ("EX_nh4_e", "EX_pi_e"):
        bounds[ids[rid]] = (-1000, 1000)
    mids = {m["id"]: j for j, m in enumerate(model["metabolites"])}
    cols = ["R1coa_cho_c", "h2o_c", "coa_c", "h_c"]
    drain = coo_matrix(([-1, -1, 1, 1], ([mids[m] for m in cols], [0] * 4)), shape=(len(mids), 1))
    augmented = hstack((matrix, drain), format="csc")
    results = []
    for name, uptake, elongase, expected in (("no_C14", 0, True, 0), ("C14", 1, True, 1),
                                              ("C14_without_elongation", 1, False, 0)):
        trial = np.vstack((bounds, [0, 1000]))
        trial[ids["EX_ttdca_e"]] = (-uptake, 0)
        if not elongase:
            trial[ids["FAS160COA"]] = 0
        x = maximize(augmented, trial, len(ids))
        flux = {r: x[ids[r]] for r in ("TTDCAFATPc", "FAS160COA", "ARTFR11")}
        assert abs(x[-1] - expected) <= 1e-7 and all(abs(v - expected) <= 1e-7 for v in flux.values())
        results.append(dict(control=name, C14_uptake_cap=uptake, **{r: f"{abs(v):.9g}" for r, v in flux.items()},
                            C16_equivalent_demand=f"{abs(x[-1]):.9g}"))
    return results


def main():
    file = ROOT / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"
    model = json.loads(file.read_bytes())
    ids, matrix, base, _ = read_model(file)
    # The two JSON releases differ in biomass objective, which this assay replaces.
    producer_ids, producer_matrix, producer_base, _ = read_model(
        file.with_name("iCHO3K_cho_prod_generic_unblocked.json"))
    assert list(ids) == list(producer_ids) and (producer_matrix != matrix).nnz == 0
    assert np.array_equal(base, producer_base)
    strict = base.copy()
    strict[matrix.getnnz(axis=0) == 1] = 0
    strict[ids["ATPM"], 0] = 0
    for rid in ("EX_h_e", "EX_o2_e", "EX_h2o_e"):
        strict[ids[rid]] = (-1000, 1000)
    for rid in ("EX_h2o2_e", "EX_co2_e", "EX_hco3_e"):
        strict[ids[rid]] = (0, 1000)
    pool = [r["id"] for r in model["reactions"] if r["subsystem"] == "R GROUP SYNTHESIS"]
    scenarios = {"release": (), "all_R_group_closed": pool, "r1253_closed": ("r1253",),
                 "r1254_closed": ("r1254",), "both_ligases_closed": ("r1253", "r1254")}
    rows = []
    for feed, (carbons, double_bonds) in FEEDS.items():
        exchange = "EX_" + feed + "_e"
        for label, blocked in scenarios.items():
            trial = strict.copy()
            trial[ids[exchange]] = (-1, 0)
            for rid in blocked:
                if rid in ids:
                    trial[ids[rid]] = 0
            x = maximize(matrix, trial, ids["EX_h2o2_e"])
            uptake = -x[ids[exchange]]
            rows.append(dict(feed=feed, carbon_atoms=carbons, double_bonds=double_bonds, scenario=label,
                             model_uptake=f"{uptake:.9g}", electron_pair_ceiling=3 * carbons - 2 - double_bonds,
                             maximum_H2O2=f"{x[ids['EX_h2o2_e']]:.9g}"))
    write_table(HERE / "n3_peroxide.tsv", rows)
    write_table(HERE / "c14_pool_controls.tsv", c14_routing(model, ids, matrix, strict))


if __name__ == "__main__":
    main()
