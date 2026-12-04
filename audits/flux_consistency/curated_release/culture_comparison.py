"""Compare the rebuilt releases with the historical 48-interval growth benchmark."""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "conditions"))
from audit_conditions import ROOT, condition_rows, read_model, scenario_bounds, solve, write_table


def main(model_dir=ROOT / "iCHO3K/Model", output_dir=HERE):
    with (HERE.parent / "excluded_reactions/culture_growth.tsv").open() as stream:
        previous = {(r["objective"], r["cell_line"], r["batch"], r["interval"]): r
                    for r in csv.DictReader(stream, delimiter="\t") if r["test"] == "baseline"}
    rows, ranges = [], []
    for objective, suffix in (("generic", "cho_generic"), ("producer", "cho_prod_generic")):
        model = model_dir / f"iCHO3K_{suffix}_unblocked.json"
        ids, matrix, base, biomass = read_model(model)
        for line, sample in condition_rows():
            batch, interval = sample["Batch ID"], sample["Interval"]
            old = previous.pop((objective, line, batch, interval))
            rates = {k: float(v) for k, v in sample.items() if k.startswith("EX_") and k != "EX_etoh_e"}
            assert len(rates) == 33
            bounds = scenario_bounds(base, ids, rates, "measured_lb")
            result = solve(matrix, bounds, biomass)
            if result.status not in (0, 2):
                raise RuntimeError(f"{objective} {line} {batch} {interval}: {result.message}")
            if result.success:
                assert np.abs(matrix @ result.x).max() <= 5e-7
                assert max((bounds[:, 0] - result.x).max(), (result.x - bounds[:, 1]).max()) <= 5e-7
            rows.append(dict(objective=objective, cell_line=line, batch=batch, interval=interval,
                             observed_net_growth_h=sample["exp_growth_rate"],
                             previous_status=old["status"], previous_maximum_h=old["maximum_growth_h"],
                             curated_status="optimal" if result.success else "infeasible",
                             curated_maximum_h=f"{result.x[biomass]:.10g}" if result.success else ""))
            if (objective, line, batch, interval) == ("generic", "WT", "U1", "P2 to P4"):
                if not result.success:
                    raise RuntimeError("The WT U1 reference condition is infeasible")
                bounds[biomass, 0] = max(0, result.x[biomass] - 1e-8)
                for rid in ("PDHm", "CSm", "ICDHxm", "ICDHyrm", "OIVD1m", "DHRT_ibcoa",
                            "OIVD3m", "2OXOADOXm", "r0509", "EX_o2_e", "EX_lac_L_e"):
                    low, high = (solve(matrix, bounds, ids[rid], direction=d) for d in (1, -1))
                    if not low.success or not high.success:
                        raise RuntimeError(f"Flux range solve failed for {rid}")
                    ranges.append(dict(reaction_id=rid, minimum_flux=f"{low.x[ids[rid]]:.10g}",
                                       maximum_flux=f"{high.x[ids[rid]]:.10g}"))
    assert len(rows) == 96 and not previous
    write_table(output_dir / "culture_comparison.tsv", rows)
    write_table(output_dir / "wt_u1_flux_ranges.tsv", ranges)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-dir", type=Path, default=ROOT / "iCHO3K/Model")
    parser.add_argument("--output-dir", type=Path, default=HERE)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    main(args.model_dir, args.output_dir)
