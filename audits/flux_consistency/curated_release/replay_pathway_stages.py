"""Recreate the four audited parent JSON snapshots from the final release and its recorded changes."""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGES = ("baseline", "carnosine", "oaadc", "folate")
VARIANTS = ("cho_generic", "cho_prod_generic")


def fingerprint(model):
    data = json.dumps(model, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(data).hexdigest()


def restore(model, change):
    for group, edits in change.items():
        previous = edits["changed"]
        model[group] = [previous.get(record["id"], record) for record in model[group]
                        if record["id"] not in edits["added_ids"]]
        for position, record in edits["removed"]:
            model[group].insert(position, record)


def replay(model_dir, output):
    ledger = json.loads((HERE / "pathway_stage_changes.json").read_bytes())
    for variant in VARIANTS:
        name = f"iCHO3K_{variant}_unblocked.json"
        model = json.loads((model_dir / name).read_bytes())
        for stage in reversed(STAGES):
            if fingerprint(model) != ledger[stage]["sha256"][variant]:
                raise ValueError(f"{variant} differs from the audited {stage} reconstruction")
            destination = output / stage / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text(json.dumps(model, separators=(",", ":")))
            if stage != "baseline":
                restore(model, ledger[stage]["revert"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-dir", type=Path, default=HERE.parents[2] / "iCHO3K/Model")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    replay(args.model_dir, args.output)
