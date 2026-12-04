"""Challenge builder exclusions in the full curated source using the 48 measured culture intervals."""
import csv
import sys
from pathlib import Path

import gurobipy as gp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.extend([str(HERE.parent / "reconstruction"), str(HERE.parent / "conditions")])
from workbook import WorkbookNetwork, pruning_groups
from audit_conditions import INORGANICS, SINKS, condition_rows, scenario_bounds, write_table


def main():
    net = WorkbookNetwork()
    excluded = pruning_groups()
    groups = {name: {r for r, group in excluded.items() if group == name}
              for name in dict.fromkeys(excluded.values())}
    variants = {"baseline": set(), **{r: {r} for r in excluded}, **groups,
                "all_127": set(excluded)}
    candidate_panel = "--candidates" in sys.argv
    if candidate_panel:
        bckdh = {"OIVD1m", "OIVD2m", "OIVD3m"}
        variants = {"baseline": set(), "BCKDH": bckdh, "BCKDH_and_2OXOADOXm": bckdh | {"2OXOADOXm"},
                    "BCKDH_2OXOADOXm_and_ICDHxm": bckdh | {"2OXOADOXm", "ICDHxm"},
                    "OIVD1m_OIVD3m_2OXOADOXm": {"OIVD1m", "OIVD3m", "2OXOADOXm"}}
    tca_probes = {"baseline", "tca_affecting_reactions", *groups["tca_affecting_reactions"],
                  "ACONTm", "ICDHxm"}
    ref = {}
    for variant in ("generic", "producer"):
        with (HERE.parent / "conditions" / (variant + "_conditions.tsv")).open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if row["scenario"] == "measured_lb":
                    ref[variant, row["cell_line"], row["batch"], row["interval"]] = row
    base = np.column_stack([net.lower, net.upper])
    base[net.boundary] = (0, 1000)
    base[[net.ri[k] for k in INORGANICS]] = (-1000, 1000)
    base[[net.ri[k] for k in SINKS]] = (-0.001, 1000)
    base[net.ri["ATPM"], 0] = 8.5
    base[[net.ri[r] for r in excluded]] = 0
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    m = gp.Model(env=env)
    m.Params.Threads = 1
    m.Params.Method = 1
    m.Params.InfUnbdInfo = 1
    m.Params.DualReductions = 0
    m.Params.FeasibilityTol = m.Params.OptimalityTol = 1e-9
    v = m.addMVar(len(net.rid), lb=base[:, 0], ub=base[:, 1])
    m.addMConstr(net.S, v, "=", np.zeros(len(net.mid)))
    m.update()
    var = dict(zip(net.rid, m.getVars()))
    def optimum(rid, sense):
        m.setObjective(var[rid], sense)
        m.optimize()
        if m.Status not in (gp.GRB.OPTIMAL, gp.GRB.INFEASIBLE):
            m.reset()
            m.optimize()
        if m.Status == gp.GRB.INFEASIBLE:
            return None
        assert m.Status == gp.GRB.OPTIMAL, (rid, m.Status)
        return float(m.ObjVal)

    rows, ranges = [], []
    for line, sample in condition_rows():
        key = dict(cell_line=line, batch=sample["Batch ID"], interval=sample["Interval"])
        rates = {k: float(x) for k, x in sample.items() if k.startswith("EX_") and k != "EX_etoh_e"}
        bounds = scenario_bounds(base, net.ri, rates, "measured_lb")
        v.lb, v.ub = bounds[:, 0], bounds[:, 1]
        previous = set()
        # Keep one LP basis across nested add-backs and biomass objectives.
        for test, add in variants.items():
            for rid in previous - add:
                var[rid].LB = var[rid].UB = 0
            for rid in add - previous:
                index = net.ri[rid]
                var[rid].LB, var[rid].UB = net.lower[index], net.upper[index]
            previous = add
            for variant, obj in (("generic", "biomass_cho"), ("producer", "biomass_cho_prod")):
                maximum = optimum(obj, gp.GRB.MAXIMIZE)
                if test == "baseline":
                    old = ref[variant, line, key["batch"], key["interval"]]
                    assert (maximum is None) == (old["status"] == "infeasible"), (variant, key)
                    assert maximum is None or abs(maximum - float(old["biomass_h"])) < 1e-7
                rows.append(dict(**key, test=test, objective=variant,
                                 status="infeasible" if maximum is None else "optimal",
                                 maximum_growth_h="" if maximum is None else f"{maximum:.10g}"))
                if variant != "generic" or maximum is None or key["interval"] != "P2 to P4":
                    continue
                if line != "WT" or key["batch"] != "U1" or test not in tca_probes:
                    continue
                # A narrow tolerance below optimum prevents numerical infeasibility at a tight face.
                var[obj].LB = max(0.0, maximum - 1e-8)
                markers = ["PDHm", "CSm", "ACONTam", "ACONTbm", "ICDHyrm", "r0082",
                           "r0083", "r0084", "ACONTm", "ICDHxm", "EX_lac_L_e"]
                for rid in markers:
                    lo = optimum(rid, gp.GRB.MINIMIZE)
                    hi = optimum(rid, gp.GRB.MAXIMIZE)
                    assert lo is not None and hi is not None
                    ranges.append(dict(**key, test=test, growth_max_h=maximum, reaction_id=rid,
                                       min_flux=lo, max_flux=hi))
                var[obj].LB = bounds[net.ri[obj], 0]
        print(line, key["batch"], key["interval"], flush=True)
    if candidate_panel:
        write_table(HERE / "culture_candidate_modules.tsv", rows)
    else:
        write_table(HERE / "culture_growth.tsv", rows)
        write_table(HERE / "culture_tca_ranges.tsv", ranges)
    m.dispose()
    env.dispose()


if __name__ == "__main__":
    main()
