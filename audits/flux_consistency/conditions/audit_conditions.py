"""Compare released CHO models to all measured WT and ZeLa exchange conditions.

Run from any directory with Python >=3.9, NumPy and SciPy >=1.7.
"""
import argparse
import ast
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, hstack, eye, csr_matrix


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = ROOT / "Data/Uptake_Secretion_Rates"
INORGANICS = ("EX_h2o_e", "EX_h_e", "EX_o2_e", "EX_hco3_e", "EX_so4_e", "EX_pi_e")
SINKS = ("SK_Asn_X_Ser_Thr_r", "SK_Tyr_ggn_c", "SK_Ser_Thr_g", "SK_pre_prot_r")
MARKERS = ("ATPM", "EX_glc_e", "EX_lac_L_e", "EX_o2_e", "PDHm", "LDH_L", "LDH_Lm",
           "r0173", "ASP1DC", "DRPA")
ZELA_GENES = {100689064, 100774056, 100758762, 100770270, 100763413}  # Ldha + Pdk1–4
TOL = 1e-7


def write_table(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_model(path):
    model = json.loads(path.read_text())
    metabolites = {m["id"]: j for j, m in enumerate(model["metabolites"])}
    reactions = model["reactions"]
    ids = {r["id"]: j for j, r in enumerate(reactions)}
    obj, = [j for j, r in enumerate(reactions) if r.get("objective_coefficient") == 1]
    rows, cols, coefficients = [], [], []
    bounds = []
    for j, r in enumerate(reactions):
        stoich = r["metabolites"]
        name = r["id"]
        low, high = r["lower_bound"], r["upper_bound"]
        if name in INORGANICS:
            low, high = -1000, 1000
        elif name in SINKS:
            low, high = -0.001, 1000
        elif name.startswith(("EX_", "SK_", "DM_")):
            assert len(stoich) == 1 and next(iter(stoich.values())) < 0, name
            low, high = 0, 1000
        elif len(stoich) == 1:
            raise ValueError(f"Unclassified boundary {name}")
        if name == "ATPM":
            low = 8.5
        bounds.append((low, high))
        for metabolite, value in stoich.items():
            rows.append(metabolites[metabolite])
            cols.append(j)
            coefficients.append(value)
    matrix = coo_matrix((coefficients, (rows, cols)), shape=(len(metabolites), len(ids))).tocsc()
    return ids, matrix, np.array(bounds, dtype=float), obj


def run_lp(cost, **parameters):
    result = linprog(cost, method="highs", **parameters)
    if result.status not in (0, 2):
        result = linprog(cost, method="highs-ipm", **parameters)
    if result.status not in (0, 2):
        result = linprog(cost, method="highs-ds", options={"presolve":False}, **parameters)
    return result


def knockout_reactions(path):
    def available(node):
        if isinstance(node, ast.Constant) and isinstance(node.value, int):
            return node.value not in ZELA_GENES
        if isinstance(node, ast.BoolOp):
            values = [available(term) for term in node.values]
            if isinstance(node.op, ast.Or):
                return any(values)
            if isinstance(node.op, ast.And):
                return all(values)
        raise ValueError(f"Unsupported gene rule: {ast.dump(node)}")

    removed = []
    for rxn in json.loads(path.read_text())["reactions"]:
        rule = rxn["gene_reaction_rule"]
        if any(str(gene) in rule for gene in ZELA_GENES):
            if not available(ast.parse(rule, mode="eval").body):
                removed.append(rxn["id"])
    return removed


def solve(matrix, bounds, obj, direction=-1):
    cost = np.zeros(matrix.shape[1])
    cost[obj] = direction
    return run_lp(cost, A_eq=matrix, b_eq=np.zeros(matrix.shape[0]), bounds=bounds)


def parsimonious(matrix, split, bounds, obj, optimum):
    pinned = bounds.copy()
    pinned[obj] = optimum
    split_bounds = np.vstack((np.maximum(pinned, 0), np.maximum(-pinned[:, ::-1], 0)))
    sol = run_lp(np.ones(split.shape[1]), A_eq=split, b_eq=np.zeros(split.shape[0]),
                 bounds=split_bounds)
    if not sol.success:
        split_bounds[obj,0] = max(bounds[obj,0], optimum - 1e-9)
        sol = run_lp(np.ones(split.shape[1]), A_eq=split, b_eq=np.zeros(split.shape[0]),
                     bounds=split_bounds)
    if not sol.success:
        raise RuntimeError(f"pFBA failed after successful biomass optimization: {sol.message}")
    n = matrix.shape[1]
    v = sol.x[:n] - sol.x[n:]
    error = max(np.abs(matrix @ v).max(), (bounds[:, 0] - v).max(),
                (v - bounds[:, 1]).max(), abs(v[obj] - optimum))
    if error > 5e-7:
        raise ValueError(f"Solution violates original equations/bounds by {error}")
    return v, error


def condition_rows():
    for line, folder in (("WT", "WT"), ("ZeLa", "ZeLa")):
        path = DATA / f"{folder}_pkl_mat_excel/uptake_secretion_rates_{line.lower()}.csv"
        with path.open() as source:
            rows = sorted(csv.DictReader(source),
                          key=lambda r: (r["Batch ID"], int(r["Interval"].split()[0][1:])))
        for row in rows:
            yield line, row


def scenario_bounds(base, ids, rates, scenario):
    bounds = base.copy()
    for rxn, value in rates.items():
        if scenario == "band_10pct":
            width = abs(value) * 0.1
            bounds[ids[rxn]] = value - width, value + width
        else:
            bounds[ids[rxn], 0] = value
    if scenario in ("lactate_holdout", "ldh_l_holdout", "five_gene_lactate_holdout"):
        bounds[ids["EX_lac_L_e"]] = 0, 1000
    if scenario in ("ldh_l_holdout", "ldh_l_no_lactate"):
        bounds[ids["LDH_L"]] = 0
    if scenario == "ldh_l_no_lactate":
        bounds[ids["EX_lac_L_e"]] = 0
    return bounds


def diagnose(matrix, bounds, obj, ids, rates, solution):
    """Report direct re-solves; the minimum relaxation is in absolute flux units."""
    rows = []
    def trial(label, test, **details):
        alt = solve(matrix, test, obj)
        rows.append(dict(test=label, status=alt.status, growth_h=alt.x[obj] if alt.success else None, **details))
    no_atpm = bounds.copy()
    no_atpm[ids["ATPM"], 0] = 0
    trial("ATPM_min_0", no_atpm)
    if solution.success:
        # Perturb the measured lower bound with the largest local objective sensitivity.
        rxn = max(rates, key=lambda x: solution.lower.marginals[ids[x]])
        j = ids[rxn]
        if solution.lower.marginals[j] > TOL:
            altered = bounds.copy()
            amount = max(0.001, abs(rates[rxn]) * 0.01)
            altered[j, 0] -= amount
            trial("relax_one_limiting_rate", altered, changed_rate=rxn,
                  lower_bound_decrease=amount)
    else:
        n = matrix.shape[1]
        selected = np.array([ids[r] for r in rates])
        count = len(selected)
        unpinned = bounds.copy()
        unpinned[selected, 0] = -1000
        limited = coo_matrix((-np.ones(count), (np.arange(count), selected)), shape=(count,n))
        relax = run_lp(np.r_[np.zeros(n), np.ones(count)], A_eq=hstack((matrix, csr_matrix((matrix.shape[0], count)))),
                        b_eq=np.zeros(matrix.shape[0]), A_ub=hstack((limited, -eye(count))),
                        b_ub=-bounds[selected,0], bounds=np.vstack((unpinned, np.tile((0,1000), (count,1)))))
        if relax.success:
            altered = bounds.copy()
            changes = []
            for name, j, delta in zip(rates, selected, relax.x[n:]):
                if delta > TOL:
                    altered[j, 0] -= delta + 1e-8
                    changes.append(f"{name}={delta:.9g}")
            trial("minimal_measured_lower_bound_relaxation", altered, changed_rate="|".join(changes),
                  lower_bound_decrease=float(relax.fun))
    return rows


def audit(variant):
    release = variant.removesuffix("_genes")
    suffix = {"generic": "cho_generic", "producer": "cho_prod_generic", "cho_s": "cho_generic"}[release]
    path = ROOT / f"iCHO3K/Model/iCHO3K_{suffix}_unblocked.json"
    ids, matrix, base, obj = read_model(path)
    if variant == "cho_s":
        obj = ids["biomass_cho_s"]
    if variant.endswith("_genes"):
        for rxn in knockout_reactions(path):
            base[ids[rxn]] = 0
    names = list(ids)
    split = hstack((matrix, -matrix), format="csc")
    results, tests, ranges = [], [], []
    vectors = {}
    for line, row in condition_rows():
        if variant.endswith("_genes") and line != "ZeLa":
            continue
        rates = {k: float(v) for k, v in row.items() if k.startswith("EX_") and k != "EX_etoh_e"}
        assert len(rates) == 33 and rates.keys() <= ids.keys()
        group = dict(variant=variant, cell_line=line, batch=row["Batch ID"], interval=row["Interval"])
        identifier = f"{line}_{row['Batch ID']}_{row['Interval'].replace(' to ', '_')}"
        scenarios = ["measured_lb", "lactate_holdout", "band_10pct"]
        if line == "ZeLa":
            scenarios += ["ldh_l_holdout", "ldh_l_no_lactate"]
        if variant == "cho_s":
            scenarios = ["measured_lb"]
        if variant.endswith("_genes"):
            scenarios = ["five_gene_lactate_holdout"]
        for scenario in scenarios:
            bounds = scenario_bounds(base, ids, rates, scenario)
            sol = solve(matrix, bounds, obj)
            if sol.status not in (0, 2):
                raise RuntimeError(f"{identifier} {scenario}: {sol.message}")
            key = f"{identifier}__{scenario}"
            record = dict(**group, scenario=scenario, vector_column=key if sol.success else "",
                          status="optimal" if sol.success else "infeasible", biomass_objective=names[obj],
                          observed_net_growth_h=float(row["exp_growth_rate"]),
                          observed_EX_lac=rates["EX_lac_L_e"], analyzer_lactate=float(row["Lactate (Met)"]))
            if sol.success:
                flux, error = parsimonious(matrix, split, bounds, obj, sol.x[obj])
                vectors[key] = flux
                record.update(biomass_h=flux[obj], growth_error_h=flux[obj]-record["observed_net_growth_h"],
                              lactate_error=flux[ids["EX_lac_L_e"]]-record["observed_EX_lac"],
                              lactate_analyzer_error=flux[ids["EX_lac_L_e"]]-record["analyzer_lactate"],
                              max_residual=error, active_rxns=int(np.sum(np.abs(flux)>TOL)))
                record.update({name: flux[ids[name]] for name in MARKERS})
                if variant=="generic" and row["Batch ID"] in ("U1","U5") and row["Interval"]=="P2 to P4" and scenario in ("measured_lb","lactate_holdout","ldh_l_holdout"):
                    fixed = bounds.copy()
                    fixed[obj] = sol.x[obj]
                    for name in MARKERS:
                        if name == "ATPM": continue
                        lower=solve(matrix,fixed,ids[name],1)
                        upper=solve(matrix,fixed,ids[name],-1)
                        if not lower.success or not upper.success: raise RuntimeError(name)
                        ranges.append(dict(**group,scenario=scenario,reaction=name,
                                           min_flux=lower.x[ids[name]], pFBA=flux[ids[name]],max_flux=upper.x[ids[name]]))
            results.append(record)
            if scenario=="measured_lb" and variant != "cho_s":
                tests.extend(dict(**group, **r) for r in diagnose(matrix,bounds,obj,ids,rates,sol))
    write_table(HERE / f"{variant}_conditions.tsv", results)
    if tests:
        write_table(HERE / f"{variant}_diagnostics.tsv", tests)
    if ranges:
        write_table(HERE / f"{variant}_selected_fva.tsv", ranges)
    # Preserve raw double precision, including tiny solver residuals. Only exact -0 becomes 0.
    with (HERE / f"{variant}_fluxes.tsv").open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["reaction_id", *vectors])
        for i,name in enumerate(names):
            writer.writerow([name, *(repr(float(v[i])) if v[i] else "0" for v in vectors.values())])
    print(variant, len(results), "scenarios;", len(vectors), "feasible;", len(ids), "reactions;",
          "sha256", hashlib.sha256(path.read_bytes()).hexdigest(), "numpy",np.__version__, "scipy",scipy.__version__,flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("variant", choices=("generic","producer","cho_s","generic_genes","producer_genes"))
    audit(parser.parse_args().variant)
