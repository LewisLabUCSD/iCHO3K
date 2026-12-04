"""Measure native net secretion and distinguish it from a synthetic drain."""
import csv

from network_lp import ACTIVE, DRAIN_MEDIA, HERE, LP, Network, write_table


def main():
    net = Network()
    with (HERE / "metabolite_production.tsv").open() as stream:
        metabolites = {r["metabolite"]: r for r in csv.DictReader(stream, delimiter="\t")}
    rows = {}
    for mode in DRAIN_MEDIA:
        lp = LP(net, mode)
        for j, reaction in enumerate(net.rx):
            if not net.boundary[j]:
                continue
            ((met, coefficient),) = reaction["metabolites"].items()
            assert coefficient == -1
            rid = reaction["id"]
            row = rows.setdefault(rid, [rid, met])
            if float(metabolites[met][mode]) <= ACTIVE:
                # Any positive net secretion could be reallocated to the same
                # synthetic drain, with native net flux set to zero. Thus an
                # impossible drain is sufficient to exclude positive secretion.
                row.append("0")
                continue
            native = lp.v[j]
            original_upper = lp.hi[j]
            if mode == "closed":
                native.UB = reaction["upper_bound"]
            native.Obj = 1
            score = lp.solve()
            native.Obj = 0
            native.UB = original_upper
            row.append(f"{0 if abs(score) <= ACTIVE else score:.10g}")
        lp.close()
    write_table(
        "native_boundary_secretion.tsv",
        ["reaction", "metabolite", "closed_except_test_outlet", *DRAIN_MEDIA[1:]],
        rows.values(),
    )


if __name__ == "__main__":
    main()
