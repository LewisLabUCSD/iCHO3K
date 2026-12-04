"""Trace glucose oxidation with no external oxygen or alternate electron acceptor."""
import csv
import numpy as np
from audit_phenotypes import Network, HERE, GLUCOSE, export


def main():
    n = Network()
    raw = list(csv.DictReader((HERE.parent / "structure/reaction_chemistry.tsv").open(), delimiter="\t"))
    flagged = [r["reaction"] for r in raw if r["category"] == "concrete" and r["balance_as_encoded"] != "balanced_as_written"]
    results, witnesses = [], []
    for label, clamps in [
        ("aerobic_glucose", []), ("anoxic_glucose", []), ("anoxic_oxidation_only", []),
        ("anoxic_oxidation_no_HMR_3321", ["HMR_3321"]),
        ("anoxic_oxidation_no_RE1519X", ["RE1519X"]),
        ("anoxic_oxidation_excluding_concrete_imbalances", flagged),
    ]:
        b = n.medium(GLUCOSE)
        if label.startswith("anoxic"):
            b[n.idx["EX_o2_e"]] = 0
        if label.startswith("anoxic_oxidation"):
            for i in n.boundaries:
                b[i] = 0
            for key, bounds in {"EX_glc_e":(-10,0), "EX_h_e":(-1000,1000),
                                "EX_h2o_e":(-1000,1000), "EX_co2_e":(0,1000)}.items():
                b[n.idx[key]] = bounds
        for key in clamps:
            b[n.idx[key]] = 0
        s,value,flux = n.solve(b,"ATPM",True)
        results.append(dict(assay=label,status=s,ATP_maintenance=round(value,9),blocked_reactions=len(clamps)))
        if value > 1e-7:
            for i in np.flatnonzero(abs(flux)>1e-7):
                witnesses.append(dict(assay=label,reaction=n.r[i]["id"],flux=round(flux[i],9)))
    export(HERE/"anoxic_redox.tsv",results,("assay","status","ATP_maintenance","blocked_reactions"))
    export(HERE/"anoxic_witnesses.tsv",witnesses,("assay","reaction","flux"))


if __name__ == "__main__":
    main()
