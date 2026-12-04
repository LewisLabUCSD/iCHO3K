"""Compare the same 48 WT and ZeLa culture intervals at each pathway curation step."""
import argparse
import csv
import json
import sys
from pathlib import Path

from cobra.io import load_json_model

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "Python/Utils"))
from section5_pfba import all_samples, simulate


def benchmark(model_dir, stage, knockout_gene=None):
    parent = model_dir / "iCHO3K_cho_generic_unblocked.json"
    producer = model_dir / "iCHO3K_cho_prod_generic_unblocked.json"
    # Section 5 replaces the objective in both parents with the same CHO-S biomass.
    # Verify that the two networks would give the same optimization problem.
    a, b = (json.loads(path.read_bytes()) for path in (parent, producer))
    for network in (a, b):
        for reaction in network["reactions"]:
            reaction.pop("objective_coefficient", None)
    for key in ("reactions", "metabolites", "genes"):
        if {r["id"]: r for r in a[key]} != {r["id"]: r for r in b[key]}:
            raise ValueError(f"The two parents have different {key} in {stage}")
    model = load_json_model(parent)
    # This model is local to the benchmark. The stored release and workbook are untouched.
    if knockout_gene is not None:
        model.genes.get_by_id(knockout_gene).knock_out()
    rows = []
    for sample in all_samples().values():
        attempts = simulate(model, "current", sample, legacy_sensitivity=False)
        result = attempts[-1]
        rows.append(dict(stage=stage, sample=sample["name"], cell_line=sample["line"],
                         batch=sample["batch"], interval=sample["interval"], observed_h=sample["observed"],
                         measured_status=attempts[0]["status"], last_attempt=result["attempt"],
                         growth_h=result["growth_h"], ATPM=result["ATPM"], EX_o2_e=result["EX_o2_e"],
                         status=result["status"]))
        if knockout_gene is not None:
            rows[-1]["knockout_gene"] = knockout_gene
    if len(rows) != 48 or sum(row["cell_line"] == "WT" for row in rows) != 18:
        raise ValueError("Incomplete WT or ZeLa culture benchmark")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-dir", type=Path, default=ROOT / "iCHO3K/Model")
    parser.add_argument("--stage", required=True, choices=["baseline", "carnosine", "oaadc", "folate"])
    parser.add_argument("--knockout-gene", help="Hamster gene ID to knock out in memory for a diagnostic comparison")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = benchmark(args.model_dir, args.stage, knockout_gene=args.knockout_gene)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
