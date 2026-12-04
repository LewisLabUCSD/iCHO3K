"""Identify feasible directions at free biomass and zero compulsory flux."""
import argparse
import csv
import time

import numpy as np
from gurobipy import GRB

from network_lp import ACTIVE, DIRECTION_MEDIA, PARTS, LP, Network, write_table


def directions(net, medium):
    lp = LP(net, medium)
    m, x = lp.model, lp.x
    start = time.monotonic()
    pos = np.zeros(len(lp.v), dtype=bool)
    neg = pos.copy()
    calls = 0

    def capture():
        flux = x.X
        pos[:] |= flux > ACTIVE
        neg[:] |= flux < -ACTIVE

    # Irreversible fluxes all have the same sign after orientation. A zero
    # maximum of their summed flux is an upper bound for each member.
    ip = lp.lo >= 0
    im = lp.hi <= 0
    fixed = ip & im
    while True:
        fwd = (~pos) & ip & ~fixed
        rev = (~neg) & im & ~fixed
        if not (fwd.any() or rev.any()):
            break
        obj = fwd.astype(float) - rev.astype(float)
        m.setObjective(obj @ x, GRB.MAXIMIZE)
        score = lp.solve()
        calls += 1
        if score <= ACTIVE:
            break
        old_count = pos.sum() + neg.sum()
        capture()
        if old_count == pos.sum() + neg.sum():
            # Numerically unresolved small fluxes are settled individually below.
            break
    print(
        medium,
        "group classification",
        calls,
        int(pos.sum() + neg.sum()),
        round(time.monotonic() - start, 1),
        flush=True,
    )
    remaining = []
    if fwd.any() or rev.any():
        if score > ACTIVE:
            remaining.extend((int(j), 1) for j in np.flatnonzero(fwd))
            remaining.extend((int(j), -1) for j in np.flatnonzero(rev))
        elif abs(score) < 1e-10:
            # LP nonnegative sum=0. Fix structurally blocked irreversible columns
            # for subsequent presolve; each column's flux is bounded by that sum.
            for j in np.flatnonzero(fwd | rev):
                lp.v[j].LB = lp.v[j].UB = 0
    reversible = ~ip & ~im
    for j in np.flatnonzero(reversible):
        remaining.extend([(int(j), 1), (int(j), -1)])
    # Collect many additional witnesses before targeting remaining ambiguous signs.
    rng = np.random.default_rng(17)
    for unused in range(8):
        unknown_forward = reversible & ~pos
        unknown_reverse = reversible & ~neg
        obj = (
            rng.uniform(0.5, 1.5, len(pos)) * unknown_forward
            - rng.uniform(0.5, 1.5, len(neg)) * unknown_reverse
        )
        m.setObjective(obj @ x, GRB.MAXIMIZE)
        lp.solve()
        calls += 1
        capture()
    m.setObjective(0, GRB.MAXIMIZE)
    old_target = None
    for j, sign in remaining:
        if (pos if sign == 1 else neg)[j]:
            continue
        if old_target is not None:
            old_target.Obj = 0
        target = lp.v[j]
        target.Obj = sign
        score = lp.solve()
        calls += 1
        if score > ACTIVE:
            capture()
        old_target = target
        if calls % 500 == 0:
            print(
                medium,
                "LP count",
                calls,
                "elapsed",
                round(time.monotonic() - start, 1),
                flush=True,
            )
    lp.close()
    write_table(
        PARTS / ("directions_" + medium + ".tsv"),
        ("reaction", "forward", "reverse"),
        zip(net.rid, pos.astype(int), neg.astype(int)),
    )
    print(
        medium,
        "complete",
        len(pos),
        int(pos.sum()),
        int(neg.sum()),
        int((~(pos | neg)).sum()),
        "LPs",
        calls,
        "seconds",
        round(time.monotonic() - start, 1),
        flush=True,
    )


def combine(net):
    modes = {}
    for mode in DIRECTION_MEDIA:
        with (PARTS / ("directions_" + mode + ".tsv")).open() as f:
            modes[mode] = list(csv.DictReader(f, delimiter="\t"))
    rows = []
    for j, r in enumerate(net.rx):
        flags = []
        for mode in DIRECTION_MEDIA:
            d = modes[mode][j]
            assert d["reaction"] == r["id"]
            p, n = int(d["forward"]), int(d["reverse"])
            flags.extend([p, n, ["blocked", "forward", "reverse", "both"][p + 2 * n]])
        rows.append([r["id"], r["name"], r.get("subsystem", ""), int(net.boundary[j])] + flags)
    cols = ["reaction", "name", "subsystem", "single_metabolite_boundary"]
    for mode in DIRECTION_MEDIA:
        cols += [mode + "_forward", mode + "_reverse", mode + "_directions"]
    write_table("reaction_directions.tsv", cols, rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("medium", choices=DIRECTION_MEDIA + ("combine",))
    args = ap.parse_args()
    net = Network()
    if args.medium == "combine":
        combine(net)
    else:
        directions(net, args.medium)
