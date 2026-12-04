"""Audit release stoichiometry, formulae, charge, compartment consistency and topology."""

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
MODEL_DIR = HERE.parents[2] / "iCHO3K" / "Model"
FORMULA_TOKEN = re.compile(r"([A-Z][a-z]?)([0-9]*)")
# These tokens denote substituents/unspecified structures in this release.
# Its only Y species are GPI precursor/signal sequence placeholders.
GROUPS = {"R", "X", "Y"}
ELEMENTS = set(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co "
    "Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe "
    "Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg "
    "Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db "
    "Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og".split()
)
# Structural proxies whose formula looks concrete despite describing an aggregate
# or protein residue/heme-c carrier. Fixed-length oligosaccharides are calculable.
REPRESENTATIVE_IDS = {"M03161", "M00197", "ficytC", "focytC"}


def read_model(stem):
    with (MODEL_DIR / f"iCHO3K_cho_{stem}unblocked.json").open() as file:
        return json.load(file, parse_float=Decimal)


def formula_atoms(formula):
    if not isinstance(formula, str) or not formula:
        return None
    tokens = list(FORMULA_TOKEN.finditer(formula))
    if "".join(token.group() for token in tokens) != formula:
        return None
    atoms = Counter()
    for token in tokens:
        symbol, count = token.groups()
        if symbol not in ELEMENTS | GROUPS or (count and int(count) == 0):
            return None
        atoms[symbol] += int(count or 1)
    return atoms


def base_id(met):
    return met["id"].removesuffix("_" + met["compartment"])


def is_representative(met):
    name = met["name"].lower()
    return (base_id(met) in REPRESENTATIVE_IDS or
            any(word in name for word in ("biomass", "-pool", " pool")))


def number(value):
    if value == int(value):
        return str(int(value))
    return format(value, "f").rstrip("0").rstrip(".")


def stoich_signature(terms):
    ordered = sorted(terms.items())
    pivot = Fraction(ordered[0][1])
    return tuple((met, Fraction(value) / pivot) for met, value in ordered), pivot


def oriented_bounds(reaction, pivot):
    bounds = sorted(Fraction(reaction[key]) * pivot for key in ("lower_bound", "upper_bound"))
    if bounds[0] < 0 and bounds[1] > 0:
        return "both"
    if bounds[1] > 0:
        return "positive"
    return "negative" if bounds[0] < 0 else "closed"


def alternate_atp_products(reactions, compartments):
    """Match otherwise identical forward transformations using ATP -> ADP or AMP."""
    candidates = defaultdict(lambda: defaultdict(list))
    peers = defaultdict(list)
    for rid, rxn in reactions.items():
        terms = rxn["metabolites"]
        for compartment in compartments:
            def species(base):
                return f"{base}_{compartment}"
            if terms.get(species("atp")) != -1:
                continue
            if terms.get(species("adp")) == 1 and terms.get(species("pi")) == 1:
                product = "adp"
            elif terms.get(species("amp")) == 1 and terms.get(species("ppi")) == 1:
                product = "amp"
            else:
                continue
            excluded = {species(x) for x in ("atp", "adp", "amp", "pi", "ppi", "h", "h2o")}
            core = tuple(sorted((m, v) for m, v in terms.items() if m not in excluded))
            if len(core) >= 2:
                candidates[(compartment, core)][product].append(rid)
    for products in candidates.values():
        if "adp" in products and "amp" in products:
            for first, second in (("adp", "amp"), ("amp", "adp")):
                for rid in products[first]:
                    peers[rid].extend(products[second])
    return peers


def incidence_components(reactions):
    """Bipartite components, including boundary reactions; every reaction has terms."""
    incidences = defaultdict(set)
    for rxn, reaction in reactions.items():
        for met in reaction["metabolites"]:
            incidences[met].add(rxn)
    components = {}
    for seed in reactions:
        if seed in components:
            continue
        cluster, metabolites, stack = {seed}, set(), [seed]
        while stack:
            for met in reactions[stack.pop()]["metabolites"]:
                if met in metabolites:
                    continue
                metabolites.add(met)
                adjacent = incidences[met] - cluster
                stack.extend(adjacent)
                cluster.update(adjacent)
        description = (min(cluster), len(cluster), len(metabolites))
        for rxn in cluster:
            components[rxn] = description
    return incidences, components


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--with-directions", action="store_true",
                        help="Join the separately generated closed, distributed, and open LP direction tables.")
    args = parser.parse_args()
    model = read_model("generic_")
    production = read_model("prod_generic_")
    assert model["metabolites"] == production["metabolites"]
    assert {g["id"]: g for g in model["genes"]} == {g["id"]: g for g in production["genes"]}
    # Both exports need the same stoichiometry, bounds, GPR and other annotations.
    def without_objective(reactions):
        return [{key: value for key, value in row.items() if key != "objective_coefficient"}
                for row in reactions]
    assert without_objective(model["reactions"]) == without_objective(production["reactions"])
    reactions = {r["id"]: r for r in model["reactions"]}
    metabolites = {m["id"]: m for m in model["metabolites"]}
    parsed = {key: formula_atoms(m.get("formula")) for key, m in metabolites.items()}
    same_id = defaultdict(set)
    for met, obj in metabolites.items():
        element_vector = tuple(sorted((parsed[met] or {}).items()))
        same_id[base_id(obj)].add((element_vector, obj.get("charge")))
    inconsistent = {key for key, profiles in same_id.items() if len(profiles) > 1}
    incidence, components = incidence_components(reactions)
    atp_peers = alternate_atp_products(reactions, model["compartments"])
    signatures, group_dir = defaultdict(list), {}
    for rid, rxn in reactions.items():
        key, pivot = stoich_signature(rxn["metabolites"])
        signatures[key].append(rid)
        group_dir[rid] = oriented_bounds(rxn, pivot)
    rows = []
    for rid, rxn in reactions.items():
        terms = rxn["metabolites"]
        boundary = len(terms) == 1
        biomass = rxn["subsystem"] == "BIOMASS" and rid != "ATPM"
        formula_missing = sorted(m for m in terms if parsed[m] is None)
        charge_missing = sorted(m for m in terms if metabolites[m].get("charge") is None)
        symbolic = sorted(m for m in terms if GROUPS.intersection(parsed[m] or {}))
        representatives = sorted(m for m in terms if is_representative(metabolites[m]))
        elemental = Counter()
        for met, coefficient in terms.items():
            for element, count in (parsed[met] or {}).items():
                elemental[element] += coefficient * count
        delta = {e: v for e, v in elemental.items() if v}
        q = sum(s * (metabolites[m].get("charge") or 0) for m, s in terms.items())
        category = "concrete"
        if boundary:
            category = "boundary"
        elif biomass:
            category = "biomass"
        elif formula_missing:
            category = "missing_formula"
        elif symbolic:
            category = "symbolic"
        elif representatives:
            category = "representative"
        if formula_missing:
            balance = "unknown_formula"
        elif delta.keys() - GROUPS - {"H"}:
            balance = "heavy_element_residual"
        elif delta.keys() & GROUPS:
            balance = "group_residual"
        elif charge_missing:
            balance = "H_residual_unknown_charge" if delta else "unknown_charge"
        elif not delta and not q:
            balance = "balanced_as_written"
        elif delta.get("H") == q:
            balance = "H_plus_residual"
        elif delta and q:
            balance = "H_and_charge_residual"
        else:
            balance = "H_only" if delta else "charge_only"
        groups = signatures[stoich_signature(terms)[0]]
        peers = sorted(set(groups) - {rid})
        label, count_rxns, count_mets = components[rid]
        def side(sign):
            return " + ".join((number(abs(v)) + " " if abs(v) != 1 else "") + m
                              for m, v in terms.items() if v * sign > 0)
        rows.append({
            "reaction": rid, "name": rxn["name"], "subsystem": rxn["subsystem"],
            "gene_reaction_rule": rxn["gene_reaction_rule"],
            "confidence_score": rxn.get("annotation", {}).get("confidence_score", ""),
            "lower_bound": number(rxn["lower_bound"]), "upper_bound": number(rxn["upper_bound"]),
            "equation_stored_forward": side(-1) + " -> " + side(1),
            "category": category, "balance_as_encoded": balance,
            "element_delta_products_minus_reactants": " ".join(f"{e}={number(v)}" for e, v in sorted(delta.items())) if not formula_missing else "unknown",
            "charge_delta": "unknown" if charge_missing else number(q),
            "missing_formula": "|".join(formula_missing), "missing_charge": "|".join(charge_missing),
            "symbolic_metabolites": "|".join(symbolic), "representative_metabolites": "|".join(representatives),
            "inconsistent_base_across_compartments": "|".join(sorted({base_id(metabolites[m]) for m in terms} & inconsistent)),
            "proportional_stoichiometry_peers": "|".join(peers),
            "peer_direction_disagreement": int(any(group_dir[p] != group_dir[rid] for p in peers)),
            "alternate_atp_product_peers": "|".join(sorted(atp_peers[rid])),
            "component_id": label, "component_reactions": count_rxns, "component_metabolites": count_mets,
            "single_incidence_metabolites": "|".join(sorted(m for m in terms if len(incidence[m]) == 1)),
        })
    if args.with_directions:
        path = HERE.parent / "cycles" / "reaction_directions.tsv"
        with path.open() as source:
            flags = {r["reaction"]: r for r in csv.DictReader(source, delimiter="\t")}
        assert set(flags) == set(reactions)
        for row in rows:
            for medium in ("closed", "distributed", "open"):
                for sign in ("forward", "reverse"):
                    field = f"{medium}_{sign}"
                    row[field] = flags[row["reaction"]][field]
    with (HERE / "reaction_chemistry.tsv").open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("Reactions by category and residual")
    for key, n in sorted(Counter((r["category"], r["balance_as_encoded"]) for r in rows).items()):
        print(*key, n, sep="\t")
    print("Unconnected metabolites:", sorted(set(metabolites) - set(incidence)))
    print("Base IDs with inconsistent formula/charge:", sorted(inconsistent))
    print("Non-singleton proportional stoichiometry groups:",
          sum(len(peers) > 1 for peers in signatures.values()))


if __name__ == "__main__":
    main()
