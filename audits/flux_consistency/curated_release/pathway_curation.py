"""Test dipeptide ATP coupling, mitochondrial OAA production and cytosolic folate chemistry."""
import argparse
import csv
import sys
from pathlib import Path

from cobra import Configuration, Metabolite, Model, Reaction
from cobra.flux_analysis import pfba
from cobra.io import load_json_model
from openpyxl import load_workbook

from c22_carnitine import assay_port, isolated_network

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "reconstruction"))
from workbook import records, stoichiometry

STAGES = ("baseline", "carnosine", "oaadc", "folate")
TOL = 1e-6


def isolated_flux(network, inputs, outlets, product, knockout=()):
    """One unit of each listed input, except freely available protons."""
    with network:
        for met in inputs:
            if met in network.metabolites:
                assay_port(network, met, 1, 1000 if met == "h_c" else 1)
        for met in outlets:
            if met in network.metabolites:
                assay_port(network, met, -1, 1000)
        for rid in knockout:
            network.reactions.get_by_id(rid).knock_out()
        network.objective = assay_port(network, product, -1, 1000)
        return network.slim_optimize(error_value=None)


def glucose_medium(model):
    for boundary in model.boundary:
        boundary.bounds = (0, 1000)
    for rid in ("EX_h_e", "EX_h2o_e", "EX_o2_e", "EX_hco3_e", "EX_nh4_e", "EX_so4_e", "EX_pi_e"):
        model.reactions.get_by_id(rid).bounds = (-1000, 1000)
    model.reactions.EX_glc_e.bounds = (-10, 1000)


def pathway_checks(model, stage="folate"):
    index = STAGES.index(stage)
    rows = []

    def record(assay, value, expected=None):
        if abs(value) < 1e-9:
            value = 0.
        if expected is not None and abs(value - expected) > TOL:
            raise AssertionError((model.id, stage, assay, value, expected))
        rows.append({"assay": assay, "maximum": f"{value:.10g}"})

    def equation(rid, expected, reversible=False, gene=None):
        r = model.reactions.get_by_id(rid)
        assert {m.id: n for m, n in r.metabolites.items()} == expected, rid
        assert r.upper_bound > 0 and (r.lower_bound < 0 if reversible else r.lower_bound == 0), rid
        assert not r.check_mass_balance(), (rid, r.check_mass_balance())
        if gene is not None:
            assert r.gene_reaction_rule == gene, (rid, r.gene_reaction_rule)

    assert ("r0283" not in model.reactions) == (index >= 1)
    peptides = isolated_network(model, "dipeptides", ("CARNS1", "r0283", "r0465"))
    for rid, precursor, product in (("CARNS1", "ala_B_c", "carn_c"), ("r0465", "4abut_c", "hcarn_c")):
        adp_route = index >= 1 or rid == "CARNS1"
        nucleotides = {"adp_c": 1, "pi_c": 1} if adp_route else {"amp_c": 1, "ppi_c": 1}
        equation(rid, {precursor: -1, "his_L_c": -1, "atp_c": -1, "h_c": 1, product: 1, **nucleotides},
                 gene="100765077")
        substrates = [precursor, "his_L_c", "atp_c"]
        for naming, outlets, expected in (
            ("ADP_Pi", ("adp_c", "pi_c", "h_c"), int(adp_route)),
            ("AMP_PPi", ("amp_c", "ppi_c", "h_c"), int(index == 0)),
        ):
            record(f"isolated_{product}_{naming}", isolated_flux(peptides, substrates, outlets, product), expected)
        outlets = ("adp_c", "pi_c", "amp_c", "ppi_c", "h_c")
        record(f"isolated_{product}_without_ATP", isolated_flux(peptides, substrates[:-1], outlets, product), 0)
        with model:
            glucose_medium(model)
            model.reactions.get_by_id(f"EX_{precursor[:-2]}_e").lower_bound = -1
            model.objective = assay_port(model, product, -1, 1000)
            record(f"whole_{product}_without_histidine", model.slim_optimize(error_value=None), 0)
            model.reactions.EX_his_L_e.lower_bound = -1
            record(f"whole_{product}_with_histidine", model.slim_optimize(error_value=None), 1)

    equation("PCm", {"adp_m": 1, "atp_m": -1, "h_m": 1, "hco3_m": -1, "oaa_m": 1, "pi_m": 1, "pyr_m": -1},
             gene="100758970")
    equation("OAADC", {"co2_m": 1, "h_m": -1, "oaa_m": -1, "pyr_m": 1}, reversible=index < 2, gene="100766004")
    oaa = isolated_network(model, "oaa", ("PCm", "OAADC"))
    record("isolated_OAA_from_pyruvate_CO2_without_ATP",
           isolated_flux(oaa, ("pyr_m", "co2_m"), ("h_m",), "oaa_m"), int(index < 2))
    record("isolated_OAA_from_pyruvate_bicarbonate_ATP",
           isolated_flux(oaa, ("pyr_m", "hco3_m", "atp_m"), ("h_m", "pi_m", "adp_m"), "oaa_m"), 1)
    record("isolated_forward_oxaloacetate_decarboxylation",
           isolated_flux(oaa, ("oaa_m", "h_m"), ("co2_m",), "pyr_m"), 1)
    with model:
        glucose_medium(model)
        model.objective = assay_port(model, "oaa_m", -1, 1000)
        intact = model.slim_optimize(error_value=None)
        record("whole_mitochondrial_OAA_glucose", intact, 20)
        model.reactions.PCm.knock_out()
        residual = model.slim_optimize(error_value=None)
        record("whole_mitochondrial_OAA_glucose_without_PCm", residual)
        assert residual > TOL and intact > TOL, (stage, intact, residual)
        if index >= 2:
            assert residual < intact - TOL, (stage, intact, residual)
        else:
            assert abs(residual - intact) <= TOL, (stage, intact, residual)

    assert ("HMR_9726" not in model.reactions) == (index >= 3)
    assert "GAUGE-R03189" not in model.reactions
    folates = isolated_network(model, "folates", ("HMR_9726", "GluForTx", "FTCD", "FTHFCL"))
    for rid, gene in (("GluForTx", "100754097"), ("FTCD", "100754097"), ("FTHFCL", "100758328")):
        r = model.reactions.get_by_id(rid)
        assert r.gene_reaction_rule == gene, (rid, r.gene_reaction_rule)
        assert not r.check_mass_balance(), (rid, r.check_mass_balance())
    formyl = ("5fthf_c", "h_c")
    record("isolated_NH4_from_5_formyl_THF_without_nitrogen_donor",
           isolated_flux(folates, formyl, ("methf_c",), "nh4_c"), int(index < 3))
    formimino = ("forglu_c", "thf_c", "h_c")
    for knockout in ((), ("GluForTx",), ("FTCD",)):
        label = "_without_" + knockout[0] if knockout else ""
        record("isolated_NH4_from_FIGLU_and_THF" + label,
               isolated_flux(folates, formimino, ("glu_L_c", "methf_c"), "nh4_c", knockout), int(not knockout))
    for include_atp in (True, False):
        inputs = ("5fthf_c", "atp_c") if include_atp else ("5fthf_c",)
        record("isolated_5_formyl_THF_cycloligase_" + ("with_ATP" if include_atp else "without_ATP"),
               isolated_flux(folates, inputs, ("adp_c", "pi_c"), "methf_c"), int(include_atp))
    return rows


def source_folate_checks(path):
    """Test the complete, pre-pruning source equation and its N-formylglutamate endpoint."""
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        participants = {"5fthf_c": -1, "glu_L_c": -1, "h_c": 1, "Nforglu_c": 1, "thf_c": 1}
        neighbors = []
        source = None
        for sheet in ("Rxns", "BoundaryRxns"):
            for row in records(book, sheet):
                assert row["Reaction"] != "GAUGE-R03189"
                if row["Reaction"] == "HMR_9726" and sheet == "Rxns":
                    source = row
                if "Nforglu_c" in row["Reaction Formula"]:
                    neighbors.append(row["Reaction"])
        assert neighbors == ["HMR_9726"], neighbors
        assert source is not None
        attr = next(row for row in records(book, "Attributes") if row["Reaction"] == "HMR_9726")
        assert stoichiometry(source["Reaction Formula"]) == stoichiometry(attr["Reaction Formula"]) == participants
        assert str(source["GPR_iCHO3K"]) == "100754097"
        assert float(attr["Lower bound"]) == 0 and float(attr["Upper bound"]) > 0
        network = Model("source_glutamate_formyltransferase")
        reaction = Reaction("HMR_9726", lower_bound=float(attr["Lower bound"]), upper_bound=float(attr["Upper bound"]))
        for row in records(book, "Metabolites"):
            mid = row["BiGG ID"]
            if mid in participants:
                met = Metabolite(mid, formula=row["Formula"], charge=int(row["Charge"]), compartment="c")
                reaction.add_metabolites({met: participants[mid]})
        network.add_reactions([reaction])
    finally:
        book.close()

    assert len(reaction.metabolites) == len(participants)
    nformyl = network.metabolites.get_by_id("Nforglu_c")
    assert (nformyl.formula, nformyl.charge) == ("C6H7NO5", -2)
    assert not reaction.check_mass_balance(), reaction.check_mass_balance()
    outputs = ("h_c", "thf_c")
    inputs = ("5fthf_c", "glu_L_c")
    rows = []
    for name, feeds, expected in (("intact", inputs, 1),
                                  ("without_glutamate", inputs[:1], 0),
                                  ("without_5_formyl_THF", inputs[1:], 0)):
        value = isolated_flux(network, feeds, outputs, "Nforglu_c")
        assert abs(value - expected) <= TOL, (name, value)
        rows.append({"assay": "source_N_formylglutamate_" + name, "maximum": f"{abs(value):.10g}"})
    with network:
        for met in inputs:
            assay_port(network, met, 1)
        for met in outputs:
            assay_port(network, met, -1)
        network.objective = reaction
        value = network.slim_optimize(error_value=None)
        assert abs(value) <= TOL
        rows.append({"assay": "source_HMR_9726_without_N_formylglutamate_sink", "maximum": f"{abs(value):.10g}"})
    return rows


def oaa_witness(model, destination):
    """Save one parsimonious PCm-knockout solution and reoptimize after individual perturbations."""
    with model:
        glucose_medium(model)
        model.reactions.PCm.knock_out()
        assert model.reactions.OAADC.lower_bound == 0
        demand = assay_port(model, "oaa_m", -1, 1000)
        model.objective = demand
        sol = pfba(model)
        rows = [("pFBA", r.id, r.reaction, float(sol.fluxes[r.id]))
                for r in model.reactions if abs(sol.fluxes[r.id]) > TOL]
        for rid in ("FAOXC6DCC4DCx", "HMR_7757", "DHFR"):
            with model:
                r = model.reactions.get_by_id(rid)
                if rid == "DHFR":
                    r.lower_bound = 0
                    perturbation = "block_reverse_" + rid
                else:
                    r.knock_out()
                    perturbation = "block_" + rid
                rows.append((perturbation, demand.id, demand.reaction, model.slim_optimize(error_value=None)))
    with destination.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("scenario", "reaction", "equation", "flux_mmol_gDW_h"))
        writer.writerows((scenario, rid, eq, f"{v:.10g}") for scenario, rid, eq, v in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=STAGES, default="folate")
    parser.add_argument("--solver", default="glpk")
    parser.add_argument("--model-dir", type=Path, default=ROOT / "iCHO3K/Model")
    parser.add_argument("--workbook", type=Path, default=ROOT / "iCHO3K/Dataset/iCHO3K.xlsx",
                        help="Complete curated workbook used by the folate stage only")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--oaa-witness", type=Path, help="Optional PCm-knockout pFBA flux TSV for the generic parent")
    args = parser.parse_args()
    if args.oaa_witness and args.stage not in ("oaadc", "folate"):
        parser.error("--oaa-witness requires forward-only OAADC")
    Configuration().solver = args.solver
    rows = []
    for variant in ("cho_generic", "cho_prod_generic"):
        model = load_json_model(str(args.model_dir / f"iCHO3K_{variant}_unblocked.json"))
        checks = pathway_checks(model, args.stage)
        if variant == "cho_generic" and args.oaa_witness:
            oaa_witness(model, args.oaa_witness)
        rows.extend(dict(stage=args.stage, network=variant, **row) for row in checks)
    if args.stage == "folate":
        rows.extend(dict(stage=args.stage, network="complete_workbook", **r) for r in source_folate_checks(args.workbook))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Verified {len(rows)} pathway assays at {args.stage} ({args.solver}).")


if __name__ == "__main__":
    main()
