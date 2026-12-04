"""Join biological evidence, source records and counterfactual simulations by reaction ID."""
import csv
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOL = 1e-7
CHALLENGES = ("sealed_ATPM", "sealed_glucose", "C_free_glucose_export", "C_free_ATPM",
              "anoxic_glucose_ATPM", "masked_inorganic_peroxide", "linoleate_to_EPA", "ALA_to_arachidonate")
# Primary review decision. Some cases have a second issue described in their biological rationale.
REPRESENTED = set("""
GAUGE-R00557 GAUGE-R00558 r0083 r0084 ACONTm r0426 r0383 r0555 r1393 r0777 r0424
GAUGE-R06127 GAUGE-R06128 GAUGE-R06238 r0708 r1433 TYRA GAUGE-R07364 ACONT r0556
OIVD2m GLYCLm r0779 r0669 HMR_1996 GapFill-R01463 GapFill-R04807
""".split())
PRIORITY = set("""
NICRNS AAPSAS HMR_7741 HMR_0960 r0509 ARD RE3104R ICDHxm ICDHy r0085
ABUTDm OIVD1m OIVD3m 2OXOADOXm MACACI r2435
""".split())
UNCERTAIN = set("""
SCP22x TMNDNCCOAtx OCCOAtx r2247 r2280 r2246 r2279 r2245 r2305 r2317 r2335
BiGGRxn67 HMR_4343 RE2439C GAUGE-R02285 GAUGE-R00524 PROPAT4te r0156 r2194
r2202 r2197 r2195 r2328 r2334 r0595 r0795 r2193 UDCHOLt r2146 r2139
""".split())


def table(path):
    with (HERE / path).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def indexed(rows, key):
    result = {r[key]: r for r in rows}
    assert len(rows) == len(result)
    return result


def growth(rows):
    observed = {}
    for line in ("WT", "ZeLa"):
        path = (HERE.parents[2] / "Data/Uptake_Secretion_Rates" / (line + "_pkl_mat_excel") /
                ("uptake_secretion_rates_" + line.lower() + ".csv"))
        with path.open() as f:
            for r in csv.DictReader(f):
                observed[line, r["Batch ID"], r["Interval"]] = float(r["exp_growth_rate"])
    cases = defaultdict(dict)
    for r in rows:
        k = r["objective"], r["cell_line"], r["batch"], r["interval"]
        assert k not in cases[r["test"]]
        cases[r["test"]][k] = float(r["maximum_growth_h"]) if r["status"] == "optimal" else None
    assert len(cases["baseline"]) == 96
    output = {}
    for test, results in cases.items():
        assert results.keys() == cases["baseline"].keys()
        rec = {}
        for objective in ("generic", "producer"):
            samples = [k for k in results if k[0] == objective]
            known = [k for k in samples if cases["baseline"][k] is not None]
            assert all(results[k] is not None for k in known)
            deltas = [results[k] - cases["baseline"][k] for k in known]
            assert min(deltas) >= -TOL, (test, min(deltas))
            rec[objective + "_newly_feasible_of_48"] = sum(results[k] is not None for k in samples) - len(known)
            rec[objective + "_higher_growth_in_previously_feasible"] = sum(d > TOL for d in deltas)
            rec[objective + "_max_growth_increase_h"] = max(deltas) if max(deltas) > TOL else 0
            rec[objective + "_mean_absolute_growth_error_on_baseline_feasible_h"] = (
                sum(abs(results[k] - observed[k[1:]]) for k in known) / len(known))
        output[test] = rec
    return output


def main():
    src = indexed(table("source_inventory.tsv"), "reaction_id")
    bio = indexed(table("biology_first.tsv") + table("biology_second.tsv"), "reaction_id")
    sims = indexed(table("addback_individual.tsv"), "reaction")
    assert len(src) == 127 and src.keys() == sims.keys() == bio.keys()
    assert (REPRESENTED | PRIORITY | UNCERTAIN) <= src.keys()
    assert not (REPRESENTED & PRIORITY or REPRESENTED & UNCERTAIN or PRIORITY & UNCERTAIN)
    culture = growth(table("culture_growth.tsv"))
    modules = growth(table("culture_candidate_modules.tsv"))
    decisions = {**culture, **modules}
    with (HERE / "growth_summary.tsv").open("w", newline="") as out:
        writer = csv.DictWriter(out, ["test", *next(iter(decisions.values()))],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(dict(test=key, **value) for key, value in decisions.items())
    interaction = defaultdict(list)
    for pair in table("addback_pairs.tsv"):
        a, b = pair["reaction_A"], pair["reaction_B"]
        for rid, partner in ((a, b), (b, a)):
            interaction[rid].append(pair["assay"] + ": " + partner)
    rows = []
    for rid, s in src.items():
        b, f = bio[rid], sims[rid]
        assert b["rationale"].strip() and b["recommended_action"].strip()
        flags = [k for k in CHALLENGES if float(f[k]) > TOL]
        active = any(abs(float(f[k])) > TOL for k in ("open_single_min", "open_single_max"))
        cycles = any(abs(float(f[k])) > TOL for k in ("sealed_single_min", "sealed_single_max"))
        if flags:
            finding = "Restores one or more abnormal net outputs"
        elif cycles:
            finding = "Internal closed-system circulation; no screened abnormal net output alone"
        elif active:
            finding = "Can carry flux; no screened abnormal net output alone"
        else:
            finding = "Blocked when restored alone under builder-open bounds"
        if rid in REPRESENTED:
            decision = "Prefer the equivalent or corrected existing pathway"
        elif rid in PRIORITY:
            decision = "Prioritize physiological representation for testing"
        elif rid in UNCERTAIN:
            decision = "Hold for evidence on the encoded activity or coupling"
        else:
            decision = "Revise equation, compartment, bound, GPR or representation"
        row = dict(reaction_id=rid, builder_list=s["builder_list"], name=s["name"],
                   primary_review_decision=decision,
                   biological_assessment=b["biological_assessment"], recommended_action=b["recommended_action"],
                   model_result_as_single_addback=finding, abnormal_outputs=" | ".join(flags),
                   biological_rationale=b["rationale"], evidence_scope=b["evidence_scope"],
                   evidence_urls=b["evidence_urls"], source_gene_symbols=s["source_gene_symbols"],
                   RNA_complete_GPR_positive_of_43=s["complete_RNA_GPR_detected_samples"],
                   RNA_support=s["RNA_result"], source_equation=s["equation"],
                   source_lower=s["lower"], source_upper=s["upper"], source_confidence=s["confidence"],
                   chemical_category=s["chemical_category"], mass_charge_status=s["balance"],
                   element_delta=s["element_delta"], charge_delta=s["charge_delta"],
                   proportional_source_columns=s["proportional_columns"], source_Rxns_row=s["workbook_row"],
                   interacting_partners_in_exhaustive_pair_tests=" | ".join(interaction[rid]))
        row.update({key: value for key, value in f.items() if key not in ("reaction", "list")})
        row.update(culture[rid])
        rows.append(row)
    with (HERE / "reaction_review.tsv").open("w", newline="") as out:
        writer = csv.DictWriter(out, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
