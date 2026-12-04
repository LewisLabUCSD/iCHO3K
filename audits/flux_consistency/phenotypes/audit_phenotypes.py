"""Biological task and single-nutrient omission assays of the released iCHO3K network.

Run with Python, NumPy, and SciPy. Inputs are read-only; output tables are placed next to this script.
Flux units mmol/gDW/h except biomass, h^-1. Each added demand is open only in its own assay.
"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, hstack

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MODEL = ROOT / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"
ESSENTIAL = "his_L ile_L leu_L lys_L met_L phe_L thr_L trp_L val_L".split()
OTHER_AA = "ala_L arg_L asn_L asp_L cys_L gln_L glu_L gly pro_L ser_L tyr_L".split()
VITAMINS = "btn pnto_R fol ribflv pydxn thm ncam chol inost".split()
SALTS = dict.fromkeys("h_e h2o_e o2_e nh4_e hco3_e pi_e so4_e".split(), 1000.0)
GLUCOSE = {**SALTS, "glc_D_e": 10.0}
RICH = {**GLUCOSE, **{a + "_e": 1.0 for a in ESSENTIAL + OTHER_AA},
        **{v + "_e": 0.01 for v in VITAMINS}}
BIOMASS = ["biomass_cho", "biomass_cho_prod", "biomass_cho_s"]
MEMBERS = ("PDHm PCm OAADC ASP1DC APAT2rm MMSAD3m ACSm CSNATm CSNATr r2433 "
           "DRPA DURIPP PYNP2r RNDR4 r0570 ALDD2xm ALDD2y ACt2m CS_m CSm "
           "ATPM HMR_9726 GLUDC G6PDH2r LDH_L EX_glc_e EX_o2_e EX_hco3_e EX_lac_L_e").split()
OTHER_TARGETS = ("ala_B_c carn_c gthrd_c atp_c nad_c coa_c chsterol_c hdca_c "
                 "lnlc_c lnlnca_c tmndnc_c crvnc_c adrn_c arachd_c strdnc_c "
                 "thm_c ribflv_c pnto_R_c pydxn_c fol_c btn_c cbl2_c "
                 "oaa_m pyr_m cit_m akg_m succ_m mal_L_m atp_m accoa_m").split()


def export(path, records, keys):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, keys, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


class Network:
    def __init__(self):
        m = json.loads(MODEL.read_text())
        self.mets = {v["id"]: i for i, v in enumerate(m["metabolites"])}
        self.r = list(m["reactions"])
        self.n_original = len(self.r)
        self.boundaries = {}
        for i,r in enumerate(self.r):
            if len(r["metabolites"]) == 1:
                met, coefficient = next(iter(r["metabolites"].items()))
                assert coefficient == -1, r["id"]
                self.boundaries[i] = met
        targets = [a + "_c" for a in ESSENTIAL + OTHER_AA] + OTHER_TARGETS
        for target in targets:
            assert target in self.mets, target
            self.add_demand(target, {target: -1})
        self.add_demand("acetyl_unit", {"accoa_m": -1, "coa_m": 1})
        self.idx = {v["id"]: i for i, v in enumerate(self.r)}
        cells = [(self.mets[k], j, x) for j, r in enumerate(self.r) for k, x in r["metabolites"].items()]
        row, col, value = zip(*cells)
        self.s = coo_matrix((value, (row,col)), shape=(len(self.mets), len(self.r))).tocsr()
        self.split = hstack((self.s, -self.s)).tocsr()
        self.b = np.zeros(len(self.mets))
        self.bounds = np.array([(v["lower_bound"], v["upper_bound"]) for v in self.r])
        self.options = {"primal_feasibility_tolerance": 1e-8, "dual_feasibility_tolerance": 1e-8}

    def add_demand(self, key, equation):
        self.r.append({"id": "audit_" + key, "metabolites": equation, "lower_bound": 0, "upper_bound": 0})

    def medium(self, allowances, keep_sinks=False):
        bounds = self.bounds.copy()
        for i, met in self.boundaries.items():
            if keep_sinks and self.r[i]["id"].startswith("SK_"):
                continue
            bounds[i, 0] = -allowances.get(met, 0.0) if self.r[i]["id"].startswith("EX_") else 0.0
        return bounds

    def solve(self, bounds, target, parsimonious=False):
        j = self.idx[target]
        c = np.zeros(len(self.r))
        c[j] = -1
        result = linprog(c, A_eq=self.s, b_eq=self.b, bounds=bounds, method="highs", options=self.options)
        if not result.success:
            if result.status == 2:
                return "infeasible", None, None
            raise ValueError(result.message)
        optimum = float(result.x[j])
        if not parsimonious or optimum < 1e-7:
            return "optimal", optimum, result.x
        fixed = bounds.copy()
        fixed[j] = optimum
        split_bounds = np.vstack((np.maximum(fixed, 0), np.maximum(-fixed[:, ::-1], 0)))
        sol = linprog(np.ones(self.split.shape[1]), A_eq=self.split, b_eq=self.b, bounds=split_bounds,
                      method="highs", options=self.options)
        if not sol.success:
            raise ValueError(sol.message)
        n = len(self.r)
        return "optimal", optimum, sol.x[:n] - sol.x[n:]


def main():
    net = Network()
    results, witnesses = [], []
    standard = net.medium(GLUCOSE)

    def run(group, assay, objective, bounds, witness=False):
        status, value, flux = net.solve(bounds, objective, witness)
        results.append(dict(group=group, assay=assay, objective=objective, status=status,
                            maximum="" if value is None else round(value, 9)))
        if witness and value is not None and value > 1e-7:
            for i in np.flatnonzero(np.abs(flux) > 1e-7):
                witnesses.append(dict(assay=assay, objective=objective, reaction=net.r[i]["id"],
                                      flux=round(flux[i], 9)))
        return value

    def target(key, medium, group, assay, witness=True):
        bounds = medium.copy()
        rid = "audit_" + key
        bounds[net.idx[rid], 1] = 1000
        return run(group, assay, rid, bounds, witness)

    for aa in ESSENTIAL + OTHER_AA:
        target(aa + "_c", standard, "amino_acid_from_glucose", "glucose_" + aa)
    for met in OTHER_TARGETS:
        target(met, standard, "other_product_from_glucose", "glucose_" + met)
    for key in ["as_shipped", "defined", "defined_plus_shipped_sinks"]:
        bounds = net.bounds.copy() if key == "as_shipped" else net.medium(RICH, key.endswith("_sinks"))
        for obj in BIOMASS:
            run("growth_controls", key, obj, bounds)
    for aa in ESSENTIAL + OTHER_AA + ["all_amino_acids", "all_vitamins", "none"]:
        excluded = {aa + "_e"}
        if aa == "all_amino_acids":
            excluded = {v+"_e" for v in ESSENTIAL + OTHER_AA}
        if aa == "all_vitamins":
            excluded = {v+"_e" for v in VITAMINS}
        allowances = {k:v for k,v in RICH.items() if k not in excluded}
        for obj in BIOMASS:
            run("single_omission", "omit_" + aa, obj, net.medium(allowances))
    for condition, blocked in {"base": [], "no_PDH": ["PDHm"], "no_DRPA": ["DRPA"],
                               "no_PDH_no_DRPA": ["PDHm","DRPA"], "no_ASP1DC": ["ASP1DC"],
                               "no_PDH_no_ASP1DC": ["PDHm","ASP1DC"],
                               "OAADC_forward_only": [], "no_PDH_OAADC_forward": []}.items():
        bounds = standard.copy()
        for rid in blocked:
            bounds[net.idx[rid]] = 0
        if "OAADC" in condition:
            bounds[net.idx["OAADC"], 0] = 0
        if condition == "no_PDH_OAADC_forward":
            bounds[net.idx["PDHm"]] = 0
        target("acetyl_unit", bounds, "acetyl", condition)
    for value in (1, 10, 20):
        bounds = standard.copy()
        bounds[net.idx["audit_acetyl_unit"]] = value
        run("fixed_acetyl", "fixed_" + str(value), "audit_acetyl_unit", bounds, True)
    for rid in ("ASP1DC",):
        bounds = standard.copy()
        bounds[net.idx[rid]] = 0
        target("ala_B_c", bounds, "pathway_control", "beta_alanine_without_ASP1DC")
    for rid in ("PCm", "OAADC"):
        bounds = standard.copy()
        bounds[net.idx[rid]] = 0
        target("oaa_m", bounds, "pathway_control", "oaa_without_" + rid)
    chain_mismatches = ["FAE224", "HACD224", "3HAD224n6m", "3HAD224n6p", "ACACT224n6m", "ACACT224n6p"]
    for label, excluded, forward_only in [
        ("exclude_HACD224", ["HACD224"], []),
        ("exclude_six_chain_mismatches", chain_mismatches, []),
        ("forward_desaturation", [], ["GapFill-R07933"]),
        ("forward_acyl_ligase", [], ["RE3114R"]),
        ("forward_ATP_transport", [], ["STRDNCCOAtxc"]),
    ]:
        bounds = standard.copy()
        for rid in excluded:
            bounds[net.idx[rid]] = 0
        for rid in forward_only:
            bounds[net.idx[rid], 0] = 0
        for met in ("lnlnca_c", "tmndnc_c", "crvnc_c"):
            target(met, bounds, "omega3_controls", met + "_" + label, witness=False)
    export(HERE / "tasks.tsv", results, ("group","assay","objective","status","maximum"))
    export(HERE / "pfba_witnesses.tsv", witnesses, ("assay","objective","reaction","flux"))
    focus = [row for row in witnesses if row["reaction"] in MEMBERS]
    export(HERE / "selected_fluxes.tsv", focus, ("assay","objective","reaction","flux"))


if __name__ == "__main__":
    main()
