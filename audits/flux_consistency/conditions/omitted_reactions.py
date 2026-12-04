"""Test individual workbook reactions on in-memory copies of the generic JSON."""
import json

import numpy as np
from openpyxl import load_workbook
from scipy.sparse import csr_matrix, hstack, vstack

from audit_conditions import HERE, ROOT, TOL, condition_rows, parsimonious, read_model, scenario_bounds, solve, write_table


TARGETS = ("ACONTm", "ICDHxm", "OIVD1m", "OIVD2m", "OIVD3m", "2OXOADOXm")
workbook = load_workbook(ROOT / "iCHO3K/Dataset/iCHO3K.xlsx", read_only=True, data_only=True)


def source_rows(tab):
    values = workbook[tab].values
    headers = next(values)
    result = {}
    for number, row in enumerate(values, 2):
        data = dict(zip(headers,row))
        identifier = data["Reaction"]
        if identifier in TARGETS:
            assert identifier not in result
            result[identifier] = (number,data)
    assert set(result) == set(TARGETS)
    return result


def coefficients(formula):
    # These six reactions have unit stoichiometric coefficients throughout.
    left, right = formula.replace("<=>","-->").split("-->")
    out = {}
    for sign, side in ((-1,left),(1,right)):
        for term in side.strip().split(" + "):
            assert len(term.split()) == 1 and term not in out, (formula,term)
            out[term] = sign
    return out


def max_flux(S,bounds,index):
    result = solve(S,bounds,index)
    if not result.success:
        raise RuntimeError(result.message)
    return float(result.x[index])


path = ROOT / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"
model = json.loads(path.read_text())
met_index = {m["id"]:i for i,m in enumerate(model["metabolites"])}
ids, base_S, base_bounds, biomass = read_model(path)
source = source_rows("Rxns")
attrs = source_rows("Attributes")
workbook.close()
condition = next(row for _,row in condition_rows() if row["Batch ID"]=="U1" and row["Interval"]=="P2 to P4")
rates = {k:float(v) for k,v in condition.items() if k.startswith("EX_") and k!="EX_etoh_e"}
wt = scenario_bounds(base_bounds,ids,rates,"measured_lb")
sealed = base_bounds.copy()
sealed[ids["ATPM"],0] = 0
for reaction in model["reactions"]:
    if len(reaction["metabolites"]) == 1:
        sealed[ids[reaction["id"]]] = 0

results = [dict(reaction="baseline", sealed_max_ATPM=max_flux(base_S,sealed,ids["ATPM"]),
                WT_max_growth_h=max_flux(base_S,wt,biomass))]
for rid in TARGETS:
    assert rid not in ids
    row, data = source[rid]
    attr_row, attributes = attrs[rid]
    formula = data["Reaction Formula"]
    coeff = coefficients(formula)
    lower, upper = (float(attributes[k]) for k in ("Lower bound","Upper bound"))
    missing = sorted(set(coeff)-set(met_index))
    met = dict(met_index)
    met.update({m:len(met_index)+i for i,m in enumerate(missing)})
    col = np.zeros(len(met))
    for name,value in coeff.items():
        col[met[name]] = value
    same = [r["id"] for r in model["reactions"] if r["metabolites"]==coeff]
    reverse = [r["id"] for r in model["reactions"] if r["metabolites"]=={m:-v for m,v in coeff.items()}]
    S = vstack((base_S,csr_matrix((len(missing),base_S.shape[1]))))
    S = hstack((S,csr_matrix(col[:,None])),format="csc")
    augmented_wt = np.vstack((wt,[lower,upper]))
    augmented_sealed = np.vstack((sealed,[lower,upper]))
    sealed_max = max_flux(S,augmented_sealed,len(ids))
    cycle = ""
    if sealed_max > 1 - TOL:
        unit = augmented_sealed.copy()
        unit[-1] = 1
        flux,_ = parsimonious(S,hstack((S,-S),format="csc"),unit,len(ids),1)
        cycle = "|".join(f"{name}={v:.8g}" for name,v in zip([*ids,rid],flux) if abs(v)>TOL)
    optimum = max_flux(S,augmented_wt,biomass)
    growing = augmented_wt.copy()
    growing[biomass] = optimum
    results.append(dict(reaction=rid, formula=formula, lower_bound=lower, upper_bound=upper,
                        Rxns_row=row, Attributes_row=attr_row, missing_from_release="|".join(missing),
                        identical_release_ids="|".join(same), opposite_release_ids="|".join(reverse),
                        sealed_max_ATPM=max_flux(S,augmented_sealed,ids["ATPM"]),
                        sealed_max_forward=sealed_max, sealed_unit_forward_cycle=cycle,
                        WT_max_growth_h=optimum, WT_growth_delta_h=optimum-results[0]["WT_max_growth_h"],
                        WT_max_forward_any_growth=max_flux(S,augmented_wt,len(ids)),
                        WT_max_forward_at_max_growth=max_flux(S,growing,len(ids))))
write_table(HERE/"omitted_reaction_addbacks.tsv",results)
