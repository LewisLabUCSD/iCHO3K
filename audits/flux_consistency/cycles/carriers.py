"""Probe local hydrolysis and redox capacity without imposing growth."""
import itertools

from network_lp import ACTIVE, LP, Network, write_table


def probes(net):
    compartments = sorted({m["compartment"] for m in net.met})
    # Base metabolite names with coefficients at the model's protonation state.
    hydrolysis = []
    for prefix in ["a", "g", "c", "u", "i", "da", "dg", "dc", "dt", "du"]:
        ntp = prefix + "tp"
        hydrolysis.append((ntp.upper(), {ntp: -1, prefix + "dp": 1, "h2o": -1, "pi": 1, "h": 1}))
    hydrolysis += [
        ("PPi", {"ppi": -1, "h2o": -1, "pi": 2, "h": 1}),
        ("phosphocreatine", {"pcreat": -1, "h2o": -1, "creat": 1, "pi": 1}),
    ]
    # Each explicitly dumps TWO electrons. The half-reaction is atom-balanced
    # and intentionally has a +2 product-minus-reactant charge imbalance.
    pairs = [
        ("NADH", {"nadh": -1, "nad": 1, "h": 1}),
        ("NADPH", {"nadph": -1, "nadp": 1, "h": 1}),
        ("FADH2", {"fadh2": -1, "fad": 1, "h": 2}),
        ("ubiquinol", {"q10h2": -1, "q10": 1, "h": 2}),
        ("glutathione", {"gthrd": -2, "gthox": 1, "h": 2}),
        ("thioredoxin", {"trdrd": -1, "trdox": 1, "h": 2}),
        ("cytochrome_c", {"focytC": -2, "ficytC": 2}),
        ("cytochrome_b5", {"focytb5": -2, "ficytb5": 2}),
    ]
    catalog = [("hydrolysis", k, d) for k, d in hydrolysis]
    for k, d in pairs:
        catalog.append(("electron_drain", k, d))
        catalog.append(("electron_supply", k, {q: -v for q, v in d.items()}))
        coupled = d.copy()
        coupled["h"] = coupled.get("h", 0) - 2
        coupled.update({"o2": -0.5, "h2o": 1})
        catalog.append(("oxygen_coupled_oxidation", k, coupled))
    for comp, (kind, name, base) in itertools.product(compartments, catalog):
        st = {k + "_" + comp: v for k, v in base.items() if v}
        if all(k in net.mi for k in st):
            yield kind, name, comp, st


def forms(st):
    def side(s):
        return " + ".join(
            (str(abs(v)) + " " if abs(v) != 1 else "") + k for k, v in st.items() if v * s > 0
        )

    return (side(-1) or "∅") + " -> " + (side(1) or "∅")


def main():
    net = Network()
    rows = []
    for mode in (
        "closed",
        "inorganic_oxic",
        "inorganic_anoxic",
        "carbon_free_oxic",
        "distributed",
        "glucose_control",
    ):
        lp = LP(net, "inorganic_oxic" if mode == "glucose_control" else mode)
        if mode == "glucose_control":
            lp.v[net.ri["EX_glc_e"]].LB = -1
        for kind, name, comp, st in probes(net):
            probe = lp.probe(st, "probe")
            probe.Obj = 1
            score = lp.solve()
            rows.append(
                (mode, kind, name, comp, forms(st), f"{0 if abs(score)<=ACTIVE else score:.10g}")
            )
            lp.model.remove(probe)
        lp.close()
        print("energy probes completed", mode, flush=True)
    write_table(
        "carrier_probes.tsv",
        ["medium", "probe", "carrier", "compartment", "equation", "max_flux_capped_at_1000"],
        rows,
    )


if __name__ == "__main__":
    main()
