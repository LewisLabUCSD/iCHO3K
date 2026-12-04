"""Aggregate the condition-level results after all three model runs."""
import csv
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean

from scipy.sparse import hstack

from audit_conditions import HERE, ROOT, TOL, condition_rows, parsimonious, read_model, scenario_bounds, solve, write_table


def read_table(path):
    with Path(path).open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


rows = []
for variant in ("generic", "producer", "cho_s", "generic_genes", "producer_genes"):
    rows.extend(read_table(HERE / f"{variant}_conditions.tsv"))


def summarize(groups):
    summaries = []
    for group, conditions in groups.items():
        active = [r for r in conditions if r["status"] == "optimal"]
        err = [float(r["growth_error_h"]) for r in active]
        errors_growing = [float(r["growth_error_h"]) for r in active if float(r["observed_net_growth_h"]) > 0]
        lac_err = [float(r["lactate_error"]) for r in active]
        summary = dict(n_conditions=len(conditions), n_feasible=len(active),
                       n_observed_growth_positive=sum(float(r["observed_net_growth_h"]) > 0 for r in conditions),
                       n_feasible_observed_growth_positive=len(errors_growing),
                       n_growing_feasible=sum(float(r["biomass_h"]) > TOL for r in active),
                       n_positive_lactate_pFBA=sum(float(r["EX_lac_L_e"]) > TOL for r in active))
        if active:
            summary.update(mean_measured_net_growth_h=mean(float(r["observed_net_growth_h"]) for r in active),
                           mean_predicted_growth_h=mean(float(r["biomass_h"]) for r in active),
                           mean_growth_error_h=mean(err), mean_abs_growth_error_h=mean(map(abs,err)),
                           mean_measured_lactate=mean(float(r["observed_EX_lac"]) for r in active),
                           mean_predicted_lactate=mean(float(r["EX_lac_L_e"]) for r in active),
                           mean_lactate_error=mean(lac_err), mean_abs_lactate_error=mean(map(abs,lac_err)),
                           max_residual=max(float(r["max_residual"]) for r in active))
        if errors_growing:
            summary.update(mean_abs_growth_error_positive_only_h=mean(map(abs, errors_growing)))
        summaries.append((group,summary))
    return summaries


for fields, filename in [
    (("variant", "cell_line", "scenario"), "summary.tsv"),
    (("variant", "cell_line", "scenario", "interval"), "interval_summary.tsv"),
]:
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[f] for f in fields)].append(row)
    data = [dict(zip(fields,group), **summary) for group,summary in summarize(groups)]
    write_table(HERE / filename, data)

# Resolve the day 0–2 positive phenylalanine and tyrosine secretion requirements
# independently from maintenance, keeping every other measured lower bound.
ids, matrix, base, obj = read_model(ROOT / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json")
row = next(r for line,r in condition_rows() if r["Batch ID"]=="U1" and r["Interval"]=="P0 to P2")
rates = {k:float(v) for k,v in row.items() if k.startswith("EX_") and k!="EX_etoh_e"}
controls = scenario_bounds(base,ids,rates,"measured_lb")
checks = []
for maintenance, phe, tyr in (
    (8.5, rates["EX_phe_L_e"], rates["EX_tyr_L_e"]),
    (0, rates["EX_phe_L_e"], rates["EX_tyr_L_e"]),
    (0, 0, rates["EX_tyr_L_e"]),
    (0, rates["EX_phe_L_e"], 0),
    (8.5, 0, 0),
    (0, 0, 0),
    (0, -0.01, -0.01),
):
    bounds = controls.copy()
    bounds[ids["ATPM"],0] = maintenance
    bounds[ids["EX_phe_L_e"],0] = phe
    bounds[ids["EX_tyr_L_e"],0] = tyr
    solution = solve(matrix,bounds,obj)
    checks.append(dict(ATPM_lower=maintenance,EX_phe_L_e_lower=phe,EX_tyr_L_e_lower=tyr,
                       status="optimal" if solution.success else "infeasible",
                       predicted_growth_h=solution.x[obj] if solution.success else None))
write_table(HERE / "wt_u1_p0_p2_aromatics.tsv", checks)

# Compare local compensation at identical measured bounds and the native objective.
path = ROOT / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"
reactions = json.loads(path.read_text())["reactions"]
row = next(r for line,r in condition_rows() if r["Batch ID"]=="U1" and r["Interval"]=="P2 to P4")
rates = {k:float(v) for k,v in row.items() if k.startswith("EX_") and k!="EX_etoh_e"}
controls = scenario_bounds(base,ids,rates,"measured_lb")
split = hstack((matrix,-matrix), format="csc")
checks = []
for label, blocked, forward in (
    ("baseline", (), False),
    ("PCm_off", ("PCm",), False),
    ("OAADC_forward", (), True),
    ("PCm_off_OAADC_forward", ("PCm",), True),
    ("PDHm_off", ("PDHm",), False),
    ("PDHm_ASP1DC_off", ("PDHm","ASP1DC"), False),
):
    bounds = controls.copy()
    for name in blocked:
        bounds[ids[name]] = 0
    if forward:
        bounds[ids["OAADC"],0] = 0
    optimum = solve(matrix, bounds, obj)
    if not optimum.success:
        raise RuntimeError(f"{label}: {optimum.message}")
    flux, error = parsimonious(matrix, split, bounds, obj, optimum.x[obj])
    result = dict(scenario=label, biomass_h=flux[obj], measured_growth_h=float(row["exp_growth_rate"]),
                  max_residual=error)
    result.update({name:flux[ids[name]] for name in ("PCm","OAADC","PDHm","ASP1DC","MMSAD3m","ACSm","CSNATm","DRPA")})
    for met in ("oaa_m","accoa_m","msa_m","ala_B_m","ala_B_c","3hpp_m","prpncoa_m","ppcoa_m"):
        positive = [(rxn["id"],v * rxn["metabolites"].get(met,0)) for rxn,v in zip(reactions,flux)]
        result[f"{met}_producers_contribution"] = "|".join(
            f"{name}={rate:.9g}" for name,rate in sorted(positive,key=lambda x:-x[1]) if rate>TOL)
    checks.append(result)
write_table(HERE / "wt_u1_p2_p4_pyruvate_controls.tsv", checks)
