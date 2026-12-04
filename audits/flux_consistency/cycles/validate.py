"""Independent HiGHS checks for representative directions, synthetic targets and witnesses."""
import csv

import numpy as np
import scipy
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, hstack

from carriers import probes
from network_lp import ACTIVE, DIRECTION_MEDIA, HERE, Network, write_table


def read(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    n = Network()
    flags = {r["reaction"]: r for r in read("reaction_directions.tsv")}
    rows = []
    rg = np.random.default_rng(20261204)
    sample = set(rg.choice(n.rid, 24, replace=False)) | {
        "PDHm",
        "ATPM",
        "r2433",
        "r0149",
        "r0497",
        "ACOAD183n3p",
        "HMR_3316",
        "ADRNCPT1",
        "ASP1DC",
    }

    def record(mode, kind, name, sign, expected, observed):
        rows.append(
            [
                mode,
                kind,
                name,
                sign,
                int(expected),
                f"{observed:.10g}",
                int(observed > ACTIVE) == int(expected),
            ]
        )
        if (observed > ACTIVE) != bool(expected):
            raise AssertionError(rows[-1])

    zero = np.zeros(len(n.mid))
    for mode in DIRECTION_MEDIA:
        lo, hi = n.bounds(mode)
        bounds = np.column_stack((lo, hi))
        for rid in sorted(sample):
            for sign, key in [(1, "forward"), (-1, "reverse")]:
                c = np.zeros(len(n.rid))
                c[n.ri[rid]] = -sign
                sol = linprog(c, A_eq=n.S, b_eq=zero, bounds=bounds, method="highs")
                assert sol.success, sol.message
                record(
                    mode,
                    "sample_direction",
                    rid,
                    sign,
                    int(flags[rid][mode + "_" + key]),
                    -sol.fun,
                )

    extra_catalog = {(kind, carrier, comp): st for kind, carrier, comp, st in probes(n)}

    def check_probe(mode, name, st, expected, temporary=None):
        col = np.zeros(len(n.mid))
        for k, v in st.items():
            col[n.mi[k]] = v
        S = hstack((n.S, csc_matrix(col[:, None])), format="csc")
        lo, hi = n.bounds(mode)
        for rid, (lb, ub) in (temporary or {}).items():
            lo[n.ri[rid]], hi[n.ri[rid]] = lb, ub
        c = np.zeros(len(n.rid) + 1)
        c[-1] = -1
        sol = linprog(
            c,
            A_eq=S,
            b_eq=zero,
            bounds=np.column_stack((np.append(lo, 0), np.append(hi, 1000))),
            method="highs",
        )
        assert sol.success, sol.message
        record(mode, "artificial_reaction", name, 1, expected, -sol.fun)

    for mode in ["closed", "inorganic_oxic", "inorganic_anoxic"]:
        for key, expect in [
            (("hydrolysis", "ATP", "c"), 0),
            (("hydrolysis", "CTP", "e"), 1),
            (("hydrolysis", "DTTP", "e"), 1),
            (("electron_drain", "NADH", "m"), 0),
            (("electron_supply", "NADH", "m"), 1),
        ]:
            check_probe(mode, "/".join(key), extra_catalog[key], expect)
        for met, expect in [("accoa_m", 0), ("h_c", 1), ("h2o2_c", mode == "inorganic_oxic")]:
            check_probe(mode, met, {met: -1}, expect)
    for carrier, rid in [("CTP", "r0149"), ("DTTP", "r0497")]:
        check_probe(
            "closed",
            carrier + "_forward_only",
            extra_catalog["hydrolysis", carrier, "e"],
            0,
            {rid: (0, 1000)},
        )
    check_probe(
        "inorganic_oxic",
        "peroxide_without_ACOAD183n3p",
        {"h2o2_c": -1},
        1,
        {"ACOAD183n3p": (0, 0)},
    )
    check_probe(
        "inorganic_oxic",
        "peroxide_without_both",
        {"h2o2_c": -1},
        0,
        {"ACOAD183n3p": (0, 0), "HMR_3316": (0, 0)},
    )
    check_probe("closed", "protons_without_ADRNCPT1", {"h_c": -1}, 0, {"ADRNCPT1": (0, 0)})
    for d in ["forward", "reverse"]:
        assert all(
            int(row["closed_" + d]) <= int(row["distributed_" + d]) <= int(row["open_" + d])
            for row in flags.values()
        )
    write_table(
        "independent_checks.tsv",
        [
            "medium",
            "check",
            "target",
            "direction",
            "expected_feasible",
            "HiGHS_maximum",
            "agrees",
        ],
        rows,
    )
    print(len(rows), "independent checks passed, scipy", scipy.__version__, flush=True)


if __name__ == "__main__":
    main()
