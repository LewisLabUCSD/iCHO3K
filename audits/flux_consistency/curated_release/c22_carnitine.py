"""Sealed proton demands and chain-specific C22:4/C22:5 n-6 carnitine shuttle tests."""
import argparse
import csv
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from cobra import Configuration, Model, Reaction
from cobra.io import load_json_model

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BEFORE = "85d6711a253a7dd8ba65ea17096535377e6703c3"
TOL = 1e-6

# Each entry lists the acyl transferases in c, m and r, followed by the
# cytosol–mitochondrion and cytosol–ER acylcarnitine/free-carnitine exchangers.
SHUTTLES = {
    "adrn": ("ADRNCPT1", "ADRNCPT2", "HMR_2897", "HMR_2760", "HMR_2896"),
    "dcsptn1": ("DCSPTN1CPT1", "DCSPTN1CPT2", "HMR_2899", "HMR_2764", "HMR_2898"),
}


def check_chemistry(model):
    assert "ADRNCRNt" not in model.reactions, "Uncoupled carnitine ester uniport is still present"
    for acyl, ids in SHUTTLES.items():
        for compartment, rid in zip("cmr", ids[:3]):
            ester_id = f"{acyl}crn_{compartment}"
            ester = model.metabolites.get_by_id(ester_id)
            formula = "C29H49NO4" if acyl == "adrn" else "C29H47NO4"
            assert ester.formula == formula and ester.charge == 0, (ester_id, ester.formula, ester.charge)
            reaction = model.reactions.get_by_id(rid)
            # Mitochondrial CPT2 is written in the direction of acyl-CoA formation.
            sign = -1 if compartment == "m" else 1
            expected = {f"{acyl}coa_{compartment}": -sign, f"crn_{compartment}": -sign,
                        ester_id: sign, f"coa_{compartment}": sign}
            assert {m.id: v for m, v in reaction.metabolites.items()} == expected, rid
            assert not reaction.check_mass_balance(), (rid, reaction.check_mass_balance())
        for compartment, rid in zip("mr", ids[3:]):
            reaction = model.reactions.get_by_id(rid)
            expected = {"crn_c": -1, f"crn_{compartment}": 1,
                        f"{acyl}crn_c": 1, f"{acyl}crn_{compartment}": -1}
            stoichiometry = {m.id: v for m, v in reaction.metabolites.items()}
            assert stoichiometry in (expected, {m: -v for m, v in expected.items()}), rid
            assert reaction.lower_bound < 0 < reaction.upper_bound, rid
            assert not reaction.check_mass_balance(), rid


def assay_port(model, met, direction, cap=1):
    """Allow one named input (+1) or output (−1) in the isolated control."""
    reaction = Reaction(f"test_{met}")
    reaction.add_metabolites({model.metabolites.get_by_id(met): direction})
    reaction.bounds = (0, cap)
    model.add_reactions([reaction])
    return reaction


def isolated_network(model, name, ids):
    # Omit desaturation and elongation so a cross-species product tests carrier identity.
    isolated = Model(name)
    isolated.solver = model.solver.interface
    isolated.add_reactions([model.reactions.get_by_id(rid).copy() for rid in ids if rid in model.reactions])
    return isolated


def acyl_delivery(model, source, target, compartment, blocked=None):
    with model:
        assay_port(model, source, 1)
        model.objective = assay_port(model, target, -1)
        # Supply CoA at the destination and recover the CoA released in the cytosol.
        assay_port(model, f"coa_{compartment}", 1)
        assay_port(model, "coa_c", -1)
        if blocked:
            model.reactions.get_by_id(blocked).knock_out()
        return model.slim_optimize(error_value=None)


def ester_transport(model, source, target, compartment, supply_carnitine):
    if source not in model.metabolites or target not in model.metabolites:
        return None  # C22:4 ester species are absent from the historical release.
    with model:
        assay_port(model, source, 1)
        model.objective = assay_port(model, target, -1)
        if supply_carnitine:
            assay_port(model, f"crn_{compartment}", 1)
        assay_port(model, "crn_c", -1)
        return model.slim_optimize(error_value=None)


def release_checks(model, *, curated=True):
    """Run each native proton drain separately and isolate transport from chain editing."""
    if curated:
        check_chemistry(model)
    rows = []

    def record(assay, source, product, control, value, expected):
        if value is not None and abs(value) < 1e-9:
            value = 0.0
        if expected is not None:
            assert value is not None and abs(value - expected) <= TOL, (model.id, assay, source, product, control, value)
        rows.append(dict(assay=assay, input=source, output=product, control=control,
                         status="not_in_model" if value is None else "optimal",
                         maximum="" if value is None else f"{value:.9g}"))

    with model:
        for boundary in model.boundary:
            boundary.bounds = (0, 0)
        protons = {m.id for m in model.metabolites if m.id == f"h_{m.compartment}"}
        assert {f"h_{c}" for c in ("c", "e", "g", "im", "l", "m", "n", "r", "x")} <= protons
        for met in sorted(protons):
            with model:
                drain = assay_port(model, met, -1, cap=1000)
                model.objective = drain
                value = model.slim_optimize(error_value=None)
                record("whole_model_proton_drain", "all_native_boundaries_sealed", met,
                       "single_test_drain", value, 0 if curated else None)

    transport_ids = [rid for ids in SHUTTLES.values() for rid in ids[3:]] + ["ADRNCRNt"]
    all_ids = [rid for ids in SHUTTLES.values() for rid in ids] + ["ADRNCRNt"]
    antiports = isolated_network(model, "C22_ester_exchange", transport_ids)
    shuttle = isolated_network(model, "C22_acyl_delivery", all_ids)
    for acyl, ids in SHUTTLES.items():
        for compartment, carrier in zip("mr", ids[3:]):
            source = f"{acyl}coa_c"
            for product in SHUTTLES:
                target = f"{product}coa_{compartment}"
                value = acyl_delivery(shuttle, source, target, compartment)
                record("acyl_CoA_delivery", source, target, "intact", value,
                       int(acyl == product) if curated else None)
            if curated:
                target = f"{acyl}coa_{compartment}"
                value = acyl_delivery(shuttle, source, target, compartment, blocked=carrier)
                record("acyl_CoA_delivery", source, target, "without_" + carrier, value, 0)
            source, target = f"{acyl}crn_c", f"{acyl}crn_{compartment}"
            for supplied, control in ((True, "free_carnitine_supplied"), (False, "without_free_carnitine")):
                value = ester_transport(antiports, source, target, compartment, supplied)
                record("ester_counterexchange", source, target, control, value, int(supplied) if curated else None)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", default="glpk", help="COBRApy solver (default: glpk)")
    parser.add_argument("--model-dir", type=Path, default=ROOT / "iCHO3K/Model")
    parser.add_argument("--output", type=Path, default=HERE / "c22_carnitine.tsv")
    args = parser.parse_args()
    Configuration().solver = args.solver
    rows = []
    generic = "iCHO3K_cho_generic_unblocked.json"
    with TemporaryDirectory() as directory:
        path = Path(directory) / generic
        path.write_bytes(subprocess.check_output(["git", "show", f"{BEFORE}:iCHO3K/Model/{generic}"], cwd=ROOT))
        old = release_checks(load_json_model(str(path)), curated=False)
        rows.extend(dict(network="85d6711_cho_generic", **row) for row in old)
    for variant in ("cho_generic", "cho_prod_generic"):
        path = args.model_dir / f"iCHO3K_{variant}_unblocked.json"
        checks = release_checks(load_json_model(str(path)))
        rows.extend(dict(network="curated_" + variant, **row) for row in checks)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Verified {len(rows)} C22 shuttle and sealed proton tests ({args.solver}).")


if __name__ == "__main__":
    main()
