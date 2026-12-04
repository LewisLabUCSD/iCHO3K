"""Compare section 5 pFBA on the previous/current parent and the original reduced models."""
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from cobra.io import load_json_model

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "Python"))
from Utils.section5_pfba import all_samples, run_section5, simulate

PREVIOUS = "fbe8da8"
GENERIC = "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"


def ethanol_sensitivity(current):
    """Test whether interval-medium rescues persist without imported ethanol."""
    recovered = current.loc[(current["attempt"] == "interval_medium") & (current["status"] == "optimal")]
    model = load_json_model(ROOT / GENERIC)
    samples = all_samples()
    for index, name in recovered["sample"].items():
        sample = samples[name]
        sample["medium"]["EX_etoh_e"] = (0, 0.1)
        attempts = simulate(model, "current", sample, legacy_sensitivity=False)
        assert attempts[-1]["attempt"] == "interval_medium"
        current.loc[index, "no_ethanol_uptake_status"] = attempts[-1]["status"]
        current.loc[index, "no_ethanol_uptake_growth_h"] = attempts[-1]["growth_h"]
    return current


def main():
    with TemporaryDirectory() as folder:
        path = Path(folder) / "previous.json"
        path.write_bytes(subprocess.check_output(["git", "show", f"{PREVIOUS}:{GENERIC}"], cwd=ROOT))
        previous = load_json_model(path)
    rows = []
    for sample in all_samples().values():
        rows.extend(simulate(previous, "current", sample, legacy_sensitivity=True))
    baseline = pd.DataFrame(rows)
    current = ethanol_sensitivity(run_section5(legacy_sensitivity=True))
    archive = run_section5("published", legacy_sensitivity=True)
    combined = pd.concat([baseline.assign(reconstruction=f"previous_parent_{PREVIOUS}"),
                          current.assign(reconstruction="curated_parent"),
                          archive.assign(reconstruction="published_contexts")], ignore_index=True)
    for name, group in combined.groupby("reconstruction"):
        assert group["sample"].nunique() == (27 if name == "published_contexts" else 48)
    combined = combined.drop(columns="model_source").set_index(["reconstruction", "sample"])
    combined.to_csv(HERE / "section5_pfba.tsv", sep="\t", float_format="%.10g")


if __name__ == "__main__":
    main()
