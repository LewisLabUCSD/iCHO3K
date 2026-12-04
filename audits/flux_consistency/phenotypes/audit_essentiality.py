"""Boolean single-gene deletion benchmark in one measured growth phase, WT U1 days 2–4.

Requires COBRApy for reading Boolean GPR and SciPy/NumPy for LP. Source data remain unchanged.
"""
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from cobra.core.gene import GPR

from audit_phenotypes import HERE, ROOT, MODEL, Network, export


def mapping():
    maps = []
    for path, delimiter, symbol, gene in [
        ("GPR_Mapping/cho_ncbi_genes.txt", "\t", "Symbol", "NCBI GeneID"),
        ("Orthologs/cho2human_mapping.tsv", "\t", "CHO_SYM", "CHO_ID"),
        ("Other/gene_id_mapping.csv", ",", "gene", "entrez_gene_id"),
    ]:
        ids = defaultdict(set)
        with (ROOT / "Data" / path).open() as f:
            for r in csv.DictReader(f, delimiter=delimiter):
                gid = r[gene].removesuffix(".0")
                if gid.isdigit():
                    ids[r[symbol]].add(gid)
        maps.append(ids)
    return maps


def screen_genes(filename, delimiter, field, maps):
    result = defaultdict(set)
    with (ROOT / "Data/Gene_Essentiality" / filename).open() as f:
        for row in csv.DictReader(f, delimiter=delimiter):
            key = row[field]
            if "|" in key or key.startswith(("NT_", "Intergenic", "multihit")):
                continue
            key = re.sub(r"__\d+$", "", key).strip().rstrip("_")
            for m in maps:
                if key in m:
                    if len(m[key]) == 1:
                        result[next(iter(m[key]))].add(key)
                    break
    return result


def main():
    net = Network()
    maps = mapping()
    tested = screen_genes("cho_complete_library_screening.csv", ",", "gene_id", maps)
    hits = screen_genes("cho_essential_genes.csv", "\t", "gene", maps)
    model = json.loads(MODEL.read_text())
    disabled = defaultdict(list)
    rules = defaultdict(list)
    for i,r in enumerate(model["reactions"]):
        if r["gene_reaction_rule"]:
            rules[r["gene_reaction_rule"]].append(i)
    for rule, indices in rules.items():
        gpr = GPR.from_string(rule)
        for gene in gpr.genes:
            if not gpr.eval({gene}):
                disabled[gene].extend(indices)
    medium = {met:1000 for met in "h2o_e h_e o2_e hco3_e so4_e pi_e".split()}
    bounds = net.medium(medium, keep_sinks=True)
    rate_file = ROOT / "Data/Uptake_Secretion_Rates/WT_pkl_mat_excel/uptake_secretion_rates_wt.csv"
    with rate_file.open() as f:
        rate = next(r for r in csv.DictReader(f) if r["Batch ID"] == "U1" and r["Interval"] == "P2 to P4")
    for key,value in rate.items():
        if key in net.idx and key.startswith("EX_") and key != "EX_etoh_e" and value:
            bounds[net.idx[key],0] = float(value)
    bounds[net.idx["ATPM"],0] = 8.5
    status,base,flux = net.solve(bounds,"biomass_cho",True)
    if status != "optimal" or base <= 0:
        raise ValueError("reference biomass must be positive")
    cache = {}
    results = []
    for g in sorted(x["id"] for x in model["genes"]):
        affected = tuple(sorted(disabled.get(g, ())))
        if affected not in cache:
            # The reference optimal solution remains feasible if all removed reactions carry zero flux.
            if not any(abs(flux[i]) > 1e-9 for i in affected):
                cache[affected] = ("optimal",base)
            else:
                altered = bounds.copy()
                for i in affected:
                    altered[i] = 0
                status,value,_ = net.solve(altered, "biomass_cho")
                cache[affected] = (status,value if value is not None else 0)
        status,value = cache[affected]
        if value > base + 1e-7:
            raise ValueError("gene deletion increased the unmodified maximum")
        results.append(dict(gene=g, screen_symbol="|".join(sorted(tested.get(g, set()))),
                            screen_tested=int(g in tested), screen_hit=int(g in hits) if g in tested else "",
                            disabled_reactions="|".join(net.r[i]["id"] for i in affected), status=status,
                            biomass_h_inv=round(value,9) if status=="optimal" else "",
                            relative_biomass=round(value/base,8), reference_biomass_h_inv=round(base,9)))
    export(HERE / "gene_deletions.tsv", results, list(results[0]))
    tested_rows = [r for r in results if r["screen_tested"]]
    summary = []
    for threshold in (0.1,0.9):
        cm = defaultdict(int)
        for r in tested_rows:
            pred = r["relative_biomass"] < threshold
            actual = bool(r["screen_hit"])
            cm[{(True,True):"TP",(True,False):"FP",(False,True):"FN",(False,False):"TN"}[pred,actual]] += 1
        summary.append(dict(reference="WT U1 P2 to P4; generic biomass", threshold_fraction=threshold,
                            tested_in_model=len(tested_rows), **cm))
    export(HERE/"gene_benchmark.tsv",summary,("reference","threshold_fraction","tested_in_model","TP","FP","FN","TN"))
    print(base,summary)


if __name__ == "__main__":
    main()
