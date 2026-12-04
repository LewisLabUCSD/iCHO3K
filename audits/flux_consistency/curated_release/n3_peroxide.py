"""Test omega-3 peroxide yields and stearidonate activation, and C14-to-lipid routing."""
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.sparse import coo_matrix, hstack

HERE = Path(__file__).resolve().parent
for directory in ("conditions", "reconstruction"):
    sys.path.insert(0, str(HERE.parent / directory))
from audit_conditions import ROOT, read_model, solve, write_table
from peroxide_yield import AFTER_TRANSAMINATION, archived_results, previous_release
from workbook import WorkbookNetwork, pruning_groups

AFTER_LIGASE_CURATION = "85d6711a253a7dd8ba65ea17096535377e6703c3"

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


def strict_medium(ids, matrix, base):
    strict = base.copy()
    strict[matrix.getnnz(axis=0) == 1] = 0
    strict[ids["ATPM"], 0] = 0
    for rid in ("EX_h_e", "EX_o2_e", "EX_h2o_e"):
        strict[ids[rid]] = (-1000, 1000)
    for rid in ("EX_h2o2_e", "EX_co2_e", "EX_hco3_e"):
        strict[ids[rid]] = (0, 1000)
    return strict


def donor_panel(ids, matrix, bounds, scenarios, *, enforce_ceiling=False):
    rows = []
    for feed, (carbons, double_bonds) in FEEDS.items():
        exchange = ids["EX_" + feed + "_e"]
        ceiling = 3 * carbons - 2 - double_bonds
        for label, blocked in scenarios.items():
            trial = bounds.copy()
            trial[exchange] = (-1, 0)
            for rid in blocked:
                trial[ids[rid]] = 0
            flux = maximize(matrix, trial, ids["EX_h2o2_e"])
            uptake, peroxide = -flux[exchange], flux[ids["EX_h2o2_e"]]
            if enforce_ceiling:
                assert 1e-7 < peroxide <= ceiling * uptake + 1e-6, (feed, uptake, peroxide, ceiling)
            rows.append(dict(feed=feed, carbon_atoms=carbons, double_bonds=double_bonds, scenario=label,
                             model_uptake=f"{uptake:.9g}", electron_pair_ceiling=ceiling,
                             maximum_H2O2=f"{peroxide:.9g}"))
    return rows


def historical_panel():
    with TemporaryDirectory() as folder:
        path = Path(folder) / "generic.json"
        ids, matrix, base, _ = previous_release(AFTER_TRANSAMINATION, path)
        scenarios = {"before": (), "before_without_r1253": ("r1253",),
                     "before_without_r1254": ("r1254",), "before_without_both": ("r1253", "r1254")}
        rows = donor_panel(ids, matrix, strict_medium(ids, matrix, base), scenarios)
        ids, matrix, base, _ = previous_release(AFTER_LIGASE_CURATION, path)
        rows.extend(donor_panel(ids, matrix, strict_medium(ids, matrix, base),
                                {"85d6711_release": ()}, enforce_ceiling=True))
    for r in archived_results(AFTER_LIGASE_CURATION, "n3_peroxide.tsv"):
        if r["scenario"] == "curated_workbook":
            rows.append({**r, "scenario": "85d6711_workbook_recorded"})
    return rows


def current_panel(ids, matrix, strict, label):
    rows = donor_panel(ids, matrix, strict, {label: ()}, enforce_ceiling=True)
    peroxide = maximize(matrix, strict, ids["EX_h2o2_e"])[ids["EX_h2o2_e"]]
    assert abs(peroxide) < 1e-7, (label, "donor-free", peroxide)
    rows.append(dict(feed="none", carbon_atoms=0, double_bonds=0, scenario=label,
                     model_uptake=0, electron_pair_ceiling=0, maximum_H2O2=0))
    return rows


def activation_controls(ids, matrix, strict):
    # Unit stearidonate uptake and glucose for energy, with native cytosolic or ER activation.
    bounds = strict.copy()
    for rid in ("EX_pi_e", "EX_nh4_e", "EX_so4_e"):
        bounds[ids[rid]] = (-1000, 1000)
    bounds[ids["EX_glc_e"]] = (-10, 0)
    bounds[ids["EX_tmndnc_e"]] = (0, 1000)
    rows = []
    for label, blocked, feed, expected in (("no_stearidonate", (), 0, 0),
                                           ("both_available", (), 1, 1),
                                           ("cytosolic_only", ("HMR_2982",), 1, 1),
                                           ("ER_only", ("FACOAL184",), 1, 1),
                                           ("both_blocked", ("FACOAL184", "HMR_2982"), 1, 0)):
        trial = bounds.copy()
        trial[ids["EX_strdnc_e"]] = (-feed, 0)
        for rid in blocked:
            trial[ids[rid]] = 0
        flux = maximize(matrix, trial, ids["EX_tmndnc_e"])
        output = flux[ids["EX_tmndnc_e"]]
        assert abs(output - expected) < 1e-6, (label, output)
        rows.append(dict(control=label, SDA_uptake_cap=feed,
                         maximum_EPA_export=f"{max(0, output):.9g}"))
    return rows


def main():
    path = ROOT / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"
    model = json.loads(path.read_bytes())
    ids, matrix, base, _ = read_model(path)
    producer_ids, producer_matrix, producer_bounds, _ = read_model(
        path.with_name("iCHO3K_cho_prod_generic_unblocked.json"))
    assert list(ids) == list(producer_ids) and (producer_matrix != matrix).nnz == 0
    assert np.array_equal(base, producer_bounds)
    assert {"r1253", "r1254"}.isdisjoint(ids)
    records = {r["id"]: r for r in model["reactions"]}
    for rid, c in (("FACOAL184", "c"), ("HMR_2982", "r")):
        reaction = records[rid]
        expected = {"strdnc": -1, "atp": -1, "coa": -1, "strdnccoa": 1, "ppi": 1, "amp": 1}
        assert reaction["metabolites"] == {f"{met}_{c}": v for met, v in expected.items()}
        assert reaction["lower_bound"] == 0 and reaction["upper_bound"] > 0
    strict = strict_medium(ids, matrix, base)
    rows = historical_panel()
    rows.extend(current_panel(ids, matrix, strict, "current_release"))
    source = WorkbookNetwork()
    assert {"r1253", "r1254"}.isdisjoint(source.ri)
    source_bounds = np.column_stack((source.lower, source.upper))
    for rid in pruning_groups():
        source_bounds[source.ri[rid]] = 0
    rows.extend(current_panel(source.ri, source.S, strict_medium(source.ri, source.S, source_bounds),
                              "current_workbook"))
    for feed in FEEDS:
        maxima = {row["scenario"]: float(row["maximum_H2O2"]) for row in rows if row["feed"] == feed}
        for single_block in ("before_without_r1253", "before_without_r1254"):
            assert abs(maxima[single_block] - maxima["before"]) < 1e-6, (feed, single_block)
        assert maxima["before"] > 3 * FEEDS[feed][0] - 2 - FEEDS[feed][1], feed
        assert abs(maxima["85d6711_release"] - maxima["before_without_both"]) < 1e-6, feed
        assert abs(maxima["85d6711_workbook_recorded"] - maxima["85d6711_release"]) < 1e-6, feed
        assert abs(maxima["current_workbook"] - maxima["current_release"]) < 1e-6, feed
    write_table(HERE / "n3_peroxide.tsv", rows)
    write_table(HERE / "stearidonate_activation.tsv", activation_controls(ids, matrix, strict))
    write_table(HERE / "c14_pool_controls.tsv", c14_routing(model, ids, matrix, strict))


if __name__ == "__main__":
    main()
