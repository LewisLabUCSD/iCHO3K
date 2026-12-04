"""Section 5 culture pFBA on the curated parent or the deposited reduced models."""
import argparse
import csv
import math
import pickle
from pathlib import Path

import pandas as pd
from cobra.flux_analysis import pfba
from cobra.io import load_json_model, load_matlab_model
from cobra.io.mat import from_mat_struct
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parents[2]
INORGANIC = ("EX_h2o_e", "EX_h_e", "EX_o2_e", "EX_hco3_e", "EX_so4_e", "EX_pi_e")
SINKS = ("SK_Asn_X_Ser_Thr_r", "SK_Tyr_ggn_c", "SK_Ser_Thr_g", "SK_pre_prot_r")
BIOMASS = "biomass_cho_s"


def read_rates(line, kind):
    directory = ROOT / "Data/Uptake_Secretion_Rates" / f"{line}_pkl_mat_excel"
    with (directory / f"uptake_secretion_{kind}_{line.lower()}_dict.pkl").open("rb") as source:
        return pickle.load(source)


def atp_exclusions(model_source):
    if model_source == "current":
        path = ROOT / "iCHO3K/Dataset/build_exclusions.tsv"
    elif model_source == "published":
        path = ROOT / "audits/flux_consistency/excluded_reactions/source_inventory.tsv"
    else:
        raise ValueError(f"Unknown model source {model_source}")
    with path.open() as source:
        return [row["reaction_id"] for row in csv.DictReader(source, delimiter="\t")
                if row["builder_list"] == "atp_loop_reactions"]


def archived_contexts(path):
    """Yield sample IDs and COBRA MATLAB structs from the deposited archive."""
    archive = loadmat(path, variable_names=["all_data"])["all_data"][0, 0]
    prefix = "Reduced_model_CF_"
    for field in archive.dtype.names:
        if not field.startswith(prefix):
            raise ValueError(f"Unexpected model field {field!r} in {path}")
        yield field[len(prefix):], archive[field][0, 0]["reduced_model"]


def context_models(directory, names, allow_archive=True):
    # Accept individual MAT files from a local extraction or the bundled publication archive.
    directory = Path(directory)
    archive_path = directory / "Reduced_Models_Context_Specific.mat"
    if allow_archive and archive_path.is_file():
        for name, struct in archived_contexts(archive_path):
            if name not in names:
                raise ValueError(f"Archived model {name} has no matching culture data")
            yield name, from_mat_struct(struct, model_id=name)
        return
    separate = {}
    for path in sorted(directory.glob("*.mat")):
        matches = [name for name in names if name in path.stem]
        if len(matches) == 1:
            if matches[0] in separate:
                raise ValueError(f"Multiple MAT files match {matches[0]} in {directory}")
            separate[matches[0]] = path
    if not separate:
        raise ValueError(f"No individually extracted models match the culture samples in {directory}.")
    for name, path in separate.items():
        yield name, load_matlab_model(path)


def prepare_archive(model, exclusions):
    """Preserve the published section's sequential, viability-dependent knockout procedure."""
    for rid in exclusions:
        if rid not in model.reactions:
            continue
        reaction = model.reactions.get_by_id(rid)
        original = reaction.bounds
        reaction.knock_out()
        if model.slim_optimize() >= 1e-6:
            continue
        if original[1] > 0:
            reaction.bounds = (max(0, original[0]), original[1])
            if model.slim_optimize() >= 1e-6:
                continue
        reaction.bounds = original


def interval_rates(line):
    data = read_rates(line, "intrvl")
    if line == "WT":
        # These are the section 2 first-interval exchange bounds used for extraction.
        path = ROOT / "Data/Uptake_Secretion_Rates/WT_pkl_mat_excel/uptake_secretion_wt_sim_p0p2.pkl"
        with path.open("rb") as source:
            for rid, medium in pickle.load(source).items():
                if rid.startswith("EX_"):
                    data[rid].update(medium)
    return data


def conditions(line, raw, intervals):
    ordered = sorted(raw["exp_growth_rate"], key=lambda k: (k[0], int(k[1].split()[0][1:])))
    for batch, interval in ordered:
        key = (batch, interval)
        name = f"{line}_{interval.split()[-1]}_Bio{140 + int(batch[1:])}"
        measured = {rid: values[key] for rid, values in raw.items()
                    if rid.startswith("EX_") and rid != "EX_etoh_e"}
        medium = {rid: values[interval] for rid, values in intervals.items()
                  if rid.startswith("EX_") and rid != "EX_etoh_e"}
        # MATLAB extraction separately allowed limited ethanol in either direction.
        medium["EX_etoh_e"] = (-0.1, 0.1)
        yield dict(name=name, line=line, batch=batch, interval=interval,
                   observed=raw["exp_growth_rate"][key], measured=measured, medium=medium)


def simulated_growth(model):
    optimum = model.slim_optimize()
    if model.solver.status == "infeasible":
        return dict(status="infeasible", growth_h=None, ATPM=None, EX_o2_e=None)
    if model.solver.status != "optimal" or not math.isfinite(optimum):
        raise RuntimeError(f"{model.id} biomass optimization returned {model.solver.status}")
    solution = pfba(model)
    growth = float(solution.fluxes[BIOMASS])
    atp = float(solution.fluxes["ATPM"])
    if (solution.status != "optimal" or abs(growth - optimum) > 1e-6
            or atp < model.reactions.ATPM.lower_bound - 1e-6):
        raise RuntimeError(f"{model.id} pFBA failed the biomass or ATP constraint")
    return dict(status="optimal", growth_h=growth, ATPM=atp, EX_o2_e=solution.fluxes.get("EX_o2_e"))


def simulate(model, model_source, sample, legacy_sensitivity):
    measured = sample["measured"]
    missing = sorted(rid for rid in measured if rid not in model.reactions)
    if model_source == "current" and "context_bounds" not in sample and missing:
        raise KeyError(f"The curated parent is missing measured exchanges: {missing}")
    # For an extracted model the exact pre-measurement medium is stored with its reactions.
    context_bounds = sample.get("context_bounds")
    interval_medium = sample["medium"] if context_bounds is None else context_bounds
    rows = []
    with model:
        model.objective = BIOMASS
        model.objective_direction = "max"
        model.reactions.get_by_id(BIOMASS).bounds = (0, 1000)
        model.reactions.ATPM.lower_bound = 8.5
        for boundary in model.boundary:
            boundary.bounds = (0, 1000)
        for rid in INORGANIC:
            if rid in model.reactions:
                model.reactions.get_by_id(rid).bounds = (-1000, 1000)
        for rid, rate in measured.items():
            if rid not in missing:
                model.reactions.get_by_id(rid).bounds = (float(rate), 1000)

        attempts = ["measured", "looser_sinks", "interval_medium"]
        if legacy_sensitivity:
            attempts.append("interval_medium_zero_ATPM")
        for attempt in attempts:
            sink_lower = -0.001 if attempt == "measured" else -0.01
            for rid in SINKS:
                if rid in model.reactions:
                    model.reactions.get_by_id(rid).bounds = (sink_lower, 1000)
            if attempt == "interval_medium":
                for rid, bounds in interval_medium.items():
                    if rid in model.reactions and rid not in SINKS and rid not in INORGANIC:
                        model.reactions.get_by_id(rid).bounds = tuple(map(float, bounds))
            if attempt == "interval_medium_zero_ATPM":
                model.reactions.ATPM.lower_bound = 0
            changed_lower = [rid for rid, rate in measured.items() if rid not in missing
                             and abs(model.reactions.get_by_id(rid).lower_bound - rate) > 1e-9]
            changed_upper = [rid for rid in measured if rid not in missing
                             and model.reactions.get_by_id(rid).upper_bound != 1000]
            outcome = simulated_growth(model)
            rows.append(dict(model_source=model_source, sample=sample["name"], cell_line=sample["line"],
                             batch=sample["batch"], interval=sample["interval"], observed_h=sample["observed"],
                             attempt=attempt, biomass=BIOMASS, ATPM_floor=model.reactions.ATPM.lower_bound,
                             four_sink_floor=sink_lower, O2_floor=(-1000 if "EX_o2_e" in model.reactions else None),
                             missing_exchanges="|".join(missing), changed_measured_lower="|".join(sorted(changed_lower)),
                             changed_measured_upper="|".join(sorted(changed_upper)), **outcome))
            if outcome["status"] == "optimal":
                break
    return rows


def all_samples():
    samples = {}
    for line in ("WT", "ZeLa"):
        for sample in conditions(line, read_rates(line, "raw"), interval_rates(line)):
            samples[sample["name"]] = sample
    return samples


def check_retired_reactions(model):
    """Check release chemistry for reactions retained by a current parent or extraction."""
    retired = [rid for rid in ("ARTFR13", "r1253", "r1254", "ADRNCRNt", "r0283", "GAUGE-R03189")
               if rid in model.reactions]
    if retired:
        raise ValueError(f"{model.id} still contains retired reactions {retired}. "
                         "Use the curated release or re-extract its condition-specific model.")

    # Require the curated coupling while allowing extra enzyme-budget terms in an extraction.
    # Zero coefficients distinguish AMP/PPi and formiminoglutamate from the intended products.
    markers = {
        "r0465": {"4abut_c": -1, "atp_c": -1, "his_L_c": -1, "adp_c": 1, "hcarn_c": 1,
                  "h_c": 1, "pi_c": 1, "amp_c": 0, "ppi_c": 0},
        "OAADC": {"oaa_m": -1, "h_m": -1, "co2_m": 1, "pyr_m": 1},
        "HMR_9726": {"5fthf_c": -1, "glu_L_c": -1, "Nforglu_c": 1, "thf_c": 1,
                     "h_c": 1, "forglu_c": 0},
    }
    for rid, expected in markers.items():
        if rid not in model.reactions:
            continue
        reaction = model.reactions.get_by_id(rid)
        actual = {met.id: coefficient for met, coefficient in reaction.metabolites.items()}
        substrate = next(met for met, coefficient in expected.items() if coefficient < 0)
        scale = actual.get(substrate, 0) / expected[substrate]
        if not scale or any(not math.isclose(actual.get(met, 0), scale * coefficient)
                            for met, coefficient in expected.items()):
            raise ValueError(f"{model.id} has an earlier or incompatible {rid} equation. "
                             "Check the source model used for extraction.")
        if rid == "OAADC" and min(scale * bound for bound in reaction.bounds) < -1e-9:
            raise ValueError(f"{model.id} allows ATP-independent pyruvate carboxylation through OAADC.")


def run_section5(model_source="current", release="cho_generic", legacy_sensitivity=False, context_directory=None):
    exclusions = atp_exclusions(model_source)
    samples = all_samples()
    rows = []
    if model_source == "published" or context_directory is not None:
        directory = context_directory or ROOT / "Data/Context_specific_models"
        models = context_models(directory, samples, allow_archive=(model_source == "published"))
    else:
        path = ROOT / "iCHO3K/Model" / f"iCHO3K_{release}_unblocked.json"
        parent = load_json_model(path)
        check_retired_reactions(parent)
        unexpected = sorted(set(exclusions) & {r.id for r in parent.reactions})
        if unexpected:
            raise ValueError(f"The curated release still contains ATP-loop exclusions: {unexpected}")
        models = ((name, parent) for name in samples)
    for name, model in models:
        if model_source == "published":
            prepare_archive(model, exclusions)
        elif context_directory is not None:
            check_retired_reactions(model)
            for rid in exclusions:
                if rid in model.reactions:
                    model.reactions.get_by_id(rid).knock_out()
        sample = samples[name]
        if model_source == "published" or context_directory is not None:
            sample["context_bounds"] = {r.id: r.bounds for r in model.boundary}
        rows.extend(simulate(model, model_source, sample, legacy_sensitivity))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-source", choices=["current", "published"], default="current")
    parser.add_argument("--release", choices=["cho_generic", "cho_prod_generic"], default="cho_generic")
    parser.add_argument("--legacy-atp-sensitivity", action="store_true")
    parser.add_argument("--context-directory", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    results = run_section5(args.model_source, args.release, args.legacy_atp_sensitivity, args.context_directory)
    results.to_csv(args.output, sep="\t", index=False, float_format="%.10g")
