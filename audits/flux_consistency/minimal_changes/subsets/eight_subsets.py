"""Four separate steady-state LPs for each of the 256 deletions among the eight suspect reactions."""

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "cycles"))
from network_lp import LP, Network
from lipid_subsets import GLUCOSE, PRODUCTS, REACTIONS, THRESHOLD

EIGHT = (*REACTIONS, "HMR_3321", "RE1519X")


def build_task(network, product=None):
    lp = LP(network, "closed" if product is None else "distributed")
    if product is None:
        for rid, (lower, upper) in {
            "EX_glc_e": (-10, 0), "EX_h_e": (-1000, 1000),
            "EX_h2o_e": (-1000, 1000), "EX_co2_e": (0, 1000)
        }.items():
            lp.v[network.ri[rid]].LB = lower
            lp.v[network.ri[rid]].UB = upper
        objective = lp.v[network.ri["ATPM"]]
    else:
        for index, is_boundary in enumerate(network.boundary):
            if is_boundary:
                reaction = network.rx[index]
                metabolite = next(iter(reaction["metabolites"]))
                lp.v[index].LB = -GLUCOSE.get(metabolite, 0) if reaction["id"].startswith("EX_") else 0
        objective = lp.probe({product:-1}, "omega_demand")
    lp.model.setObjective(objective)
    return lp


def main():
    network = Network()
    tasks = {name:build_task(network, product) for name,product in PRODUCTS.items()}
    tasks["anoxic_ATPM"] = build_task(network)
    rows = []
    for k in range(2**len(EIGHT)):
        mask = k ^ (k >> 1)
        subset = tuple(r for bit,r in enumerate(EIGHT) if mask & (1 << bit))
        row = {"n_removed":len(subset), "removed":"|".join(subset)}
        for name,lp in tasks.items():
            for rid in EIGHT:
                j = network.ri[rid]
                lp.v[j].LB = 0 if rid in subset else lp.lo[j]
                lp.v[j].UB = 0 if rid in subset else lp.hi[j]
            row[name] = max(lp.solve(), 0)
        row["all_zero"] = int(all(row[t] <= THRESHOLD for t in tasks))
        rows.append(row)
    for lp in tasks.values():
        lp.close()
    with (HERE / "eight_subsets.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda r:(r["n_removed"], r["removed"])))
    feasible = [r for r in rows if r["all_zero"]]
    smallest = min(r["n_removed"] for r in feasible)
    print("joint minimum:",smallest,"sets:",[r["removed"] for r in feasible if r["n_removed"] == smallest])


if __name__ == "__main__":
    main()
