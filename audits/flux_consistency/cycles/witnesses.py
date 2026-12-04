"""Construct explicit minimum-total-flux examples for selected positive probes."""
import csv

import numpy as np
from network_lp import ACTIVE, HERE, LP, Network, write_table
from carriers import forms, probes


def run(
    net,
    all_flux,
    stats,
    case,
    medium,
    existing=None,
    sign=1,
    probe=None,
    knockouts=(),
    forward_only=(),
):
    lp = LP(net, medium)
    for k in knockouts:
        lp.v[net.ri[k]].LB = lp.v[net.ri[k]].UB = 0
    for k in forward_only:
        lp.v[net.ri[k]].LB = 0
    interventions = ",".join([k + "=0" for k in knockouts] + [k + ">=0" for k in forward_only])
    if existing:
        target = lp.v[net.ri[existing]]
        st = {}
    else:
        st = probe
        target = lp.probe(st, "audit_probe")
    target.Obj = sign
    maximum = lp.solve()
    if maximum < ACTIVE:
        stats.append(
            [case, medium, interventions, existing or forms(st), sign, "0", "0", "0", "0", "0"]
        )
        lp.close()
        return
    requested = min(1.0, maximum)
    cost, flux = lp.min_flux(target, sign, requested)
    net_residual = net.S.dot(flux)
    for k, v in st.items():
        net_residual[net.mi[k]] += v * requested
    residual = float(np.max(np.abs(net_residual)))
    if residual > 1e-7:
        raise RuntimeError((case, residual))
    affected = np.flatnonzero(np.abs(flux) > 1e-8)
    for j in affected:
        r = net.rx[j]
        all_flux.append(
            [case, medium, r["id"], r["name"], f"{flux[j]:.10g}", forms(r["metabolites"])]
        )
    stats.append(
        [
            case,
            medium,
            interventions,
            existing or forms(st),
            sign,
            f"{maximum:.10g}",
            f"{requested:.10g}",
            len(affected),
            f"{cost:.10g}",
            f"{residual:.3g}",
        ]
    )
    lp.close()


def main():
    net = Network()
    rows, summary = [], []
    for rid, sign in [("PGI", 1), ("LDH_L", 1), ("ICDHyrm", -1), ("r2433", -1), ("PYRt2m", 1)]:
        run(net, rows, summary, "cycle_" + rid, "closed", existing=rid, sign=sign)
    for met, medium in [("h_c", "closed"), ("h_m", "closed"), ("h2o2_c", "inorganic_oxic")]:
        run(net, rows, summary, "drain_" + met, medium, probe={met: -1})
    run(
        net,
        rows,
        summary,
        "peroxide_without_ACOAD183n3p",
        "inorganic_oxic",
        probe={"h2o2_c": -1},
        knockouts=("ACOAD183n3p",),
    )
    run(
        net,
        rows,
        summary,
        "peroxide_without_ACOAD183n3p_HMR3316",
        "inorganic_oxic",
        probe={"h2o2_c": -1},
        knockouts=("ACOAD183n3p", "HMR_3316"),
    )
    run(
        net,
        rows,
        summary,
        "proton_without_ADRNCPT1",
        "closed",
        probe={"h_c": -1},
        knockouts=("ADRNCPT1",),
    )
    lookup = {(kind, name, comp): st for kind, name, comp, st in probes(net)}
    run(
        net,
        rows,
        summary,
        "local_peroxisomal_electron_disposal",
        "closed",
        probe=lookup["electron_supply", "FADH2", "x"],
    )
    for carrier, rid in [("CTP", "r0149"), ("DTTP", "r0497")]:
        run(
            net,
            rows,
            summary,
            "external_" + carrier + "_native_forward_only",
            "closed",
            probe=lookup["hydrolysis", carrier, "e"],
            forward_only=(rid,),
        )
    selected = set()
    with (HERE / "carrier_probes.tsv").open() as f:
        records = list(csv.DictReader(f, delimiter="\t"))
        for r in sorted(records, key=lambda a: {"c": 0, "m": 1}.get(a["compartment"], 2)):
            key = (r["probe"], r["carrier"], r["compartment"])
            if (
                r["medium"] not in ["closed", "inorganic_oxic"]
                or float(r["max_flux_capped_at_1000"]) <= ACTIVE
            ):
                continue
            # Examples for every positive kind/carrier, prioritizing a cytosolic or
            # mitochondrial solution; individual results for all compartments are retained.
            tag = (r["medium"], r["probe"], r["carrier"])
            if tag in selected:
                continue
            selected.add(tag)
            run(
                net,
                rows,
                summary,
                "_".join(tag + (r["compartment"],)),
                r["medium"],
                probe=lookup[key],
            )
    write_table(
        "witness_summary.tsv",
        [
            "case",
            "medium",
            "temporary_bounds",
            "target",
            "direction",
            "maximum",
            "target_magnitude",
            "active_native_reactions",
            "minimum_sum_abs_native_flux",
            "max_abs_residual",
        ],
        summary,
    )
    write_table(
        "witness_fluxes.tsv",
        ["case", "medium", "reaction", "name", "signed_flux", "reference_equation"],
        rows,
    )


if __name__ == "__main__":
    main()
