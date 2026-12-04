"""Retest both candidate packages under the original empirical and synthetic media."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "conditions"), str(HERE.parent / "phenotypes"),
                str(HERE / "lipid")]
from audit_conditions import condition_rows, read_model, scenario_bounds, solve, write_table
from audit_phenotypes import GLUCOSE, MODEL, Network
from check_lipid_edits import REPLACEMENTS, corrected


def make_candidate(name):
    net = Network()
    if name == "minimum_deletions":
        remove = ["HMR_3321", "HACD224", "ACACT224n6p"]
    elif name == "minimum_edits":
        corrected(net, {k: REPLACEMENTS[k] for k in ("HACD224", "ACACT224n6p")})
        remove = ["HMR_3321"]
    elif name == "remove_eight":
        remove = ["HMR_3321", "RE1519X", *REPLACEMENTS]
    elif name == "correct_equations":
        corrected(net)
        remove = ["HMR_3321", "RE1519X"]
    elif name == "release":
        remove = []
    else:
        raise ValueError(name)
    for rid in remove:
        net.bounds[net.idx[rid]] = 0
    return net, remove


def culture_growth(net, remove, name):
    ids, _, base, _ = read_model(MODEL)
    assert list(ids) == [r["id"] for r in net.r[:net.n_original]]
    matrix = net.s[:, :net.n_original].tocsc()
    for rid in remove:
        base[ids[rid]] = 0
    rows = []
    for line, sample in condition_rows():
        rates = {k: float(v) for k, v in sample.items() if k.startswith("EX_") and k != "EX_etoh_e"}
        bounds = scenario_bounds(base, ids, rates, "measured_lb")
        for rid in ("biomass_cho", "biomass_cho_prod"):
            j = ids[rid]
            sol = solve(matrix, bounds, j)
            assert sol.status in (0, 2), sol.message
            if sol.success:
                assert np.max(abs(matrix @ sol.x)) < 1e-7
            rows.append(dict(candidate=name, line=line, batch=sample["Batch ID"],
                             interval=sample["Interval"], objective=rid,
                             status="optimal" if sol.success else "infeasible",
                             growth_h=float(sol.x[j]) if sol.success else ""))
    return rows


def challenge(net, name):
    results = []

    def run(label, bound, target):
        status, max_rate, flux = net.solve(bound, target)
        assert status == "optimal" and np.max(np.abs(net.s @ flux)) < 1e-7
        results.append(dict(candidate=name, medium=label, target=target,
                            maximum=round(max_rate, 9)))

    for supplement in (None, "lnlnca_e", "lnlc_e", "arachd_e", "adrn_e"):
        nutrients = GLUCOSE if supplement is None else {**GLUCOSE, supplement: 1}
        label = "glucose" if supplement is None else "glucose_plus_" + supplement
        for target in ("lnlnca_c", "tmndnc_c", "crvnc_c", "arachd_c", "adrn_c", "hdca_c"):
            bounds = net.medium(nutrients)
            demand = "audit_" + target
            bounds[net.idx[demand], 1] = 1000
            run(label, bounds, demand)
    run("aerobic_glucose", net.medium(GLUCOSE), "ATPM")
    bounds = net.bounds.copy()
    for j in net.boundaries:
        bounds[j] = 0
    run("sealed", bounds, "ATPM")
    for rid, pair in {"EX_glc_e": (-10, 0), "EX_co2_e": (0, 1000),
                      "EX_h_e": (-1000, 1000), "EX_h2o_e": (-1000, 1000)}.items():
        bounds[net.idx[rid]] = pair
    run("anoxic_oxidation_only", bounds, "ATPM")
    return results


def main():
    cultures, tasks = [], []
    for name in ("release", "minimum_deletions", "minimum_edits", "correct_equations", "remove_eight"):
        net, remove = make_candidate(name)
        cultures.extend(culture_growth(net, remove, name))
        tasks.extend(challenge(net, name))
    write_table(HERE / "paired_growth.tsv", cultures)
    write_table(HERE / "paired_tasks.tsv", tasks)


if __name__ == "__main__":
    main()
