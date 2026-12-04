"""Audit every source equation and verify the builder-open blocked complement."""

import csv
import sys
from collections import Counter

import gurobipy as gp
import numpy as np

from workbook import HERE, WorkbookNetwork, pruning_groups

sys.path.insert(0, str(HERE.parent / "structure"))
from audit_chemistry import GROUPS, formula_atoms, is_representative, number


def blocked_evidence(net, retained, groups):
    """Test every putatively blocked reaction individually in each allowed sign."""
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    model = gp.Model(env=env)
    model.Params.Threads = 1
    model.Params.Method = 0
    model.Params.FeasibilityTol = model.Params.OptimalityTol = 1e-9
    lo, hi = net.lower.copy(), net.upper.copy()
    for j, rid in enumerate(net.rid):
        if rid in groups:
            lo[j] = hi[j] = 0
        elif net.boundary[j]:
            if not rid.startswith(("EX_", "SK_", "DM_")):
                raise ValueError(rid)
            lo[j], hi[j] = (0 if rid.startswith("DM_") else -1000), 1000
    x = model.addMVar(len(lo), lb=lo, ub=hi)
    model.addMConstr(net.S, x, "=", np.zeros(len(net.mid)))
    model.ModelSense = gp.GRB.MAXIMIZE
    model.update()
    variables = model.getVars()
    evidence = {}
    candidates = set(net.rid) - retained - groups.keys()
    # If the maximum sum of oriented one-way candidates is zero, each is zero.
    signed = np.zeros(len(lo))
    for rid in candidates:
        j = net.ri[rid]
        if lo[j] >= 0 and hi[j] > 0:
            signed[j] = 1
        elif hi[j] <= 0 and lo[j] < 0:
            signed[j] = -1
    model.setObjective(signed @ x)
    model.optimize()
    assert model.Status == gp.GRB.OPTIMAL and abs(model.ObjVal) < 1e-9, model.ObjVal
    for j in np.flatnonzero(signed):
        variables[j].LB = variables[j].UB = 0
        evidence[net.rid[j]] = "zero_one_way_sum"
    model.setObjective(0)
    for rid in net.rid:
        if rid not in candidates or rid in evidence:
            continue
        j = net.ri[rid]
        if lo[j] == hi[j] == 0:
            evidence[rid] = "fixed_zero_bound"
            continue
        var = variables[j]
        for sign in (1, -1):
            var.Obj = sign
            model.optimize()
            if model.Status != gp.GRB.OPTIMAL:
                model.reset()
                model.optimize()
            assert model.Status == gp.GRB.OPTIMAL and abs(model.ObjVal) < 1e-7, (rid, model.ObjVal)
        var.Obj = 0
        evidence[rid] = "zero_individual_min_max"
    model.dispose()
    env.dispose()
    assert set(evidence) == candidates
    # Retained columns under the same boundary rules have a feasible signed
    # witness in the release, which embeds in this matrix by zero extension.
    with (HERE.parent / "cycles/reaction_directions.tsv").open() as file:
        for row in csv.DictReader(file, delimiter="\t"):
            rid = row["reaction"]
            assert rid in retained and row["open_directions"] != "blocked"
            evidence[rid] = "retained_open_flux_witness"
    assert evidence.keys() == candidates | retained
    return evidence


def chemical_balance(r, net, parsed):
    terms = r["metabolites"]
    missing_formula = [m for m in terms if parsed[m] is None]
    missing_charge = [m for m in terms if net.metabolites[m]["charge"] is None]
    delta = Counter()
    for m, v in terms.items():
        for element, count in (parsed[m] or {}).items():
            delta[element] += v * count
    delta = {k:v for k,v in delta.items() if v}
    charge = sum(v * (net.metabolites[m]["charge"] or 0) for m,v in terms.items())
    if len(terms) == 1:
        category = "boundary"
    elif r["subsystem"] == "BIOMASS" and r["id"] != "ATPM":
        category = "biomass"
    elif missing_formula:
        category = "missing_formula"
    elif any(GROUPS.intersection(parsed[m]) for m in terms):
        category = "symbolic"
    elif any(is_representative(net.metabolites[m]) for m in terms):
        category = "representative"
    else:
        category = "concrete"
    if missing_formula:
        balance = "unknown_formula"
    elif delta.keys() - GROUPS - {"H"}:
        balance = "heavy_element_residual"
    elif delta.keys() & GROUPS:
        balance = "group_residual"
    elif missing_charge:
        balance = "H_residual_unknown_charge" if delta else "unknown_charge"
    elif not delta and not charge:
        balance = "balanced_as_written"
    elif delta.get("H") == charge:
        balance = "H_plus_residual"
    elif delta and charge:
        balance = "H_and_charge_residual"
    else:
        balance = "H_only" if delta else "charge_only"
    elements = " ".join(k + "=" + number(v) for k,v in sorted(delta.items()))
    return (category, balance, "unknown" if missing_formula else elements,
            "unknown" if missing_charge else number(charge), "|".join(missing_formula),
            "|".join(missing_charge))


def main():
    network = WorkbookNetwork()
    retained = network.verify_release()
    groups = pruning_groups()
    assert groups.keys() <= network.reactions.keys() and not groups.keys() & retained
    evidence = blocked_evidence(network, retained, groups)
    parsed = {k: formula_atoms(v["formula"]) for k,v in network.metabolites.items()}
    with (HERE.parent / "structure/reaction_chemistry.tsv").open() as source:
        chemistry = {r["reaction"]:r for r in csv.DictReader(source, delimiter="\t")}
    with (HERE / "source_reactions.tsv").open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        verification = ["category", "balance_as_encoded", "element_delta_products_minus_reactants",
                        "charge_delta"]
        writer.writerow(["source_sheet", "source_row", "reaction", "name", "subsystem",
                         "status", "explicit_pruning_list", "post_list_flux_evidence",
                         "source_lower_bound", "source_upper_bound", "source_equation",
                         *verification, "missing_formula", "missing_charge"])
        for rid, r in network.reactions.items():
            status = "retained" if rid in retained else "removed_as_blocked"
            if rid in groups:
                status = "explicitly_removed"
            result = chemical_balance(r, network, parsed)
            if rid in retained:
                assert tuple(chemistry[rid][col] for col in verification) == result[:4], rid
            writer.writerow([r["sheet"], r["row"], rid, r["name"], r["subsystem"],
                             status, groups.get(rid, ""), evidence.get(rid, "explicitly_removed"),
                             number(r["lower"]), number(r["upper"]), r["equation"], *result])
    print("Post-list feasibility evidence", Counter(evidence.values()))


if __name__ == "__main__":
    main()
