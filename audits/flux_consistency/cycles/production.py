"""For each intracellular or extracellular metabolite, test a single new 0..1000 drain."""
import argparse
import csv
import time

import numpy as np

from network_lp import ACTIVE, DRAIN_MEDIA, PARTS, LP, Network, write_table


def production(net, medium):
    start = time.monotonic()
    lp = LP(net, medium)
    m = lp.model
    sinks = [lp.probe({k: -1}, "drain_" + str(i)) for i, k in enumerate(net.mid)]
    m.update()
    # Combined probes provide an upper bound on the single-drain optima.
    # Once a positive probe is noted, close it for subsequent group tests.
    # At group optimum zero all remaining singleton maxima are at most zero.
    for v in sinks:
        v.Obj = 1
    candidates = set()
    group_calls = 0
    while True:
        score = lp.solve()
        group_calls += 1
        if score <= ACTIVE:
            break
        flux = np.array(m.getAttr("X", sinks))
        found = np.flatnonzero(flux > ACTIVE)
        if not len(found):
            # Rare near-tolerance aggregate; explicitly check all such targets.
            candidates.update(i for i, v in enumerate(sinks) if v.UB > 0)
            break
        for i in found:
            candidates.add(int(i))
            sinks[i].UB = 0
    for sink in sinks:
        sink.Obj = 0
        sink.UB = 0
    print(
        medium,
        "drain screen candidates",
        len(candidates),
        "group calls",
        group_calls,
        "elapsed",
        round(time.monotonic() - start, 1),
        flush=True,
    )
    highest = np.zeros(len(net.met))
    for i in sorted(candidates):
        sink = sinks[i]
        sink.UB = 1000
        sink.Obj = 1
        score = lp.solve()
        highest[i] = 0 if abs(score) <= ACTIVE else score
        sink.Obj = 0
        sink.UB = 0
    lp.close()
    rows = [(mid, int(v > ACTIVE), f"{v:.10g}") for mid, v in zip(net.mid, highest)]
    write_table(
        PARTS / ("production_" + medium + ".tsv"),
        ["metabolite", "producible", "max_drain_or_zero_below_threshold"],
        rows,
    )
    print(
        medium,
        "producible",
        int((highest > ACTIVE).sum()),
        "elapsed",
        round(time.monotonic() - start, 1),
        flush=True,
    )


def combine(net):
    by_mode = {}
    for mode in DRAIN_MEDIA:
        with (PARTS / ("production_" + mode + ".tsv")).open() as f:
            by_mode[mode] = list(csv.DictReader(f, delimiter="\t"))
    rows = []
    for i, m in enumerate(net.met):
        vals = []
        for mode in DRAIN_MEDIA:
            r = by_mode[mode][i]
            assert r["metabolite"] == m["id"]
            vals.append(r["max_drain_or_zero_below_threshold"])
        rows.append(
            [m["id"], m.get("name", ""), m.get("compartment", ""), m.get("formula", ""), *vals]
        )
    write_table(
        "metabolite_production.tsv",
        ["metabolite", "name", "compartment", "formula", *DRAIN_MEDIA],
        rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("medium", choices=DRAIN_MEDIA + ("combine",))
    args = parser.parse_args()
    net = Network()
    if args.medium == "combine":
        combine(net)
    else:
        production(net, args.medium)
