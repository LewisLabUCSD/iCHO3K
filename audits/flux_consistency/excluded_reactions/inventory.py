"""Link every builder exclusion to its current source record, chemistry and CHO RNA panel."""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

from openpyxl import load_workbook

HERE = Path(__file__).resolve().parent
sys.path.extend([str(HERE.parent / "reconstruction"), str(HERE.parent / "structure"), str(HERE.parent)])
from workbook import BOOK, WorkbookNetwork, pruning_groups, records
from source_index import chemical_balance
from audit_chemistry import formula_atoms
from reaction_index import transcript_masks


def equation_key(terms):
    # Normalization also matches a reverse-written or positively rescaled column.
    first = sorted(terms)[0]
    return tuple(sorted((met, value / terms[first]) for met, value in terms.items()))


def main():
    net = WorkbookNetwork()
    release = net.verify_release()
    groups = pruning_groups()
    assert len(groups) == 127 and not (groups.keys() & release)
    parsed = {m: formula_atoms(v["formula"]) for m, v in net.metabolites.items()}
    cols = defaultdict(list)
    for rid, record in net.reactions.items():
        cols[equation_key(record["metabolites"])].append(rid)
    score = transcript_masks()
    book = load_workbook(BOOK, read_only=True, data_only=True)
    genes = {str(r["Gene Entrez ID"]): r["Gene Symbol"] for r in records(book, "Genes")}
    meta = {r["Reaction"]: r for r in records(book, "Rxns") if r["Reaction"] in groups}
    book.close()
    out = []
    for rid, group in groups.items():
        r, row = net.reactions[rid], meta[rid]
        rule = str(row["GPR_iCHO3K"] or "").strip()
        symbols = re.sub(r"\b\d+\b", lambda m: genes.get(m[0]) or m[0], rule)
        obs, possible, rna = score(rule)
        s = r["metabolites"]
        alternatives = []
        for other in cols[equation_key(s)]:
            if other == rid:
                continue
            alt = net.reactions[other]
            met = next(iter(s))
            scale = alt["metabolites"][met] / s[met]
            # Report the allowed range in the orientation of the reviewed equation.
            limits = sorted(float(scale) * alt[k] for k in ("lower", "upper"))
            scope = "released" if other in release else "also_listed" if other in groups else "source_only"
            alternatives.append(f"{other} ({scope}, scale {scale:g}, {limits[0]:g}..{limits[1]:g})")
        cat, balance, delta, charge, missing_formula, missing_charge = chemical_balance(r, net, parsed)
        out.append(dict(reaction_id=rid, builder_list=group, workbook_row=r["row"],
                        name=r["name"], equation=r["equation"], lower=r["lower"], upper=r["upper"],
                        confidence=row["Conf. Score"], source_gpr=rule, source_gene_symbols=symbols,
                        complete_RNA_GPR_detected_samples=obs, possible_including_unmapped_samples=possible,
                        RNA_result=rna, chemical_category=cat, balance=balance, element_delta=delta,
                        charge_delta=charge, missing_formula=missing_formula, missing_charge=missing_charge,
                        proportional_columns=" | ".join(alternatives),
                        workbook_curation_notes=row["Curation Notes"], workbook_reference=row["References"]))
    with (HERE / "source_inventory.tsv").open("w", newline="") as f:
        writer = csv.DictWriter(f, out[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)


if __name__ == "__main__":
    main()
