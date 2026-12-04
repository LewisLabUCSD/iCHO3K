"""Merge independent whole-network screens and evaluate transcript support for complete Boolean GPRs."""
import ast
import csv
import json
from collections import defaultdict
from functools import reduce
from operator import and_, or_
from pathlib import Path

from cobra.core.gene import GPR

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EPS = 1e-7


def tab(path, delimiter="\t"):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def by_id(path, field="reaction"):
    return {r[field]:r for r in tab(path)}


def transcript_masks():
    rows = tab(ROOT / "Data/ZeLa Data/zela_transcriptomics_data_tpm.tsv")
    samples = [k for k in rows[0] if k != "Gene"]
    all_samples = (1 << len(samples)) - 1
    known, above = defaultdict(int), defaultdict(int)
    for row in rows:
        symbol = row["Gene"]
        for i, sample in enumerate(samples):
            if row[sample] not in ("", "NA", "nan"):
                known[symbol] |= 1 << i
                if float(row[sample]) > 0:
                    above[symbol] |= 1 << i
    symbols = defaultdict(set)
    for path, sep, symbol, gene in [
        ("GPR_Mapping/cho_ncbi_genes.txt", "\t", "Symbol", "NCBI GeneID"),
        ("Orthologs/cho2human_mapping.tsv", "\t", "CHO_SYM", "CHO_ID"),
        ("Other/gene_id_mapping.csv", ",", "gene", "entrez_gene_id"),
    ]:
        for row in tab(ROOT / "Data" / path, sep):
            gid = row[gene].removesuffix(".0")
            if gid.isdigit():
                symbols[row[symbol]].add(gid)
    gene_known, gene_above = defaultdict(int), defaultdict(int)
    for sym, ids in symbols.items():
        if len(ids) == 1:
            gid = next(iter(ids))
            gene_known[gid] |= known[sym]
            gene_above[gid] |= above[sym]
    def evaluate(node, allow_unknown):
        if isinstance(node, ast.Name):
            out = gene_above[node.id]
            if allow_unknown:
                out |= all_samples ^ gene_known[node.id]
            return out
        if isinstance(node, ast.BoolOp):
            op = and_ if isinstance(node.op, ast.And) else or_
            return reduce(op, (evaluate(child,allow_unknown) for child in node.values))
        raise TypeError(type(node))
    def score(rule):
        if not rule:
            return ("", "", "no_GPR")
        expression = GPR.from_string(rule)
        observed = evaluate(expression.body, False).bit_count()
        possible = evaluate(expression.body, True).bit_count()
        label = ("detected_in_panel" if observed else
                 "no_sample_satisfies_GPR" if not possible else "unresolved_symbol_or_TPM")
        return observed, possible, label
    return score


def main():
    model = json.loads((ROOT / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json").read_bytes())
    records = model["reactions"]
    directions = by_id(HERE / "cycles/reaction_directions.tsv")
    chemistry = by_id(HERE / "structure/reaction_chemistry.tsv")
    flux = {variant:by_id(HERE / "conditions" / f"{variant}_fluxes.tsv","reaction_id") for variant in ("generic","producer")}
    nids = {r["id"] for r in records}
    assert all(set(x) == nids for x in [chemistry, directions, *flux.values()])
    score = transcript_masks()
    rule_scores = {r["gene_reaction_rule"]:score(r["gene_reaction_rule"]) for r in records}
    result = []
    for r in records:
        rid = r["id"]
        chem = chemistry[rid]
        row = {"reaction":rid, "name":r["name"], "subsystem":r["subsystem"], "confidence":chem["confidence_score"],
               "chemical_category":chem["category"], "balance_as_encoded":chem["balance_as_encoded"]}
        for state in ("closed","open","distributed"):
            key = state + "_directions"
            row[key] = directions[rid][key]
        for variant, all_flux in flux.items():
            selected = [float(x) for k,x in all_flux[rid].items() if k.endswith("__measured_lb")]
            assert selected
            row[variant + "_feasible_cultures"] = len(selected)
            row[variant + "_active_cultures"] = sum(abs(v)>EPS for v in selected)
            row[variant + "_peak_abs_pfba"] = round(max(map(abs,selected)),9)
        obs,possible,label = rule_scores[r["gene_reaction_rule"]]
        row.update(RNA_GPR_detected_samples=obs,RNA_GPR_possible_samples=possible,RNA_panel=label)
        result.append(row)
    with (HERE/"reaction_index.tsv").open("w",newline="") as stream:
        w = csv.DictWriter(stream, result[0], delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(result)


if __name__ == "__main__":
    main()
