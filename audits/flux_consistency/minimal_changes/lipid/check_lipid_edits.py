"""Compare corrective lipid edits in memory on the generic iCHO3K release."""

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path
from scipy.sparse import hstack

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "phenotypes"))
from audit_phenotypes import GLUCOSE, MODEL, Network


REPLACEMENTS = {
    "FAE224": ("CE5156_r", "CE4833_r"),
    "HACD224": ("CE5157_r", "CE4831_r"),
    "3HAD224n6m": ("CE5157_m", "CE4831_m"),
    "3HAD224n6p": ("CE5157_x", "CE4831_x"),
    "ACACT224n6m": ("CE5156_m", "CE4833_m"),
    "ACACT224n6p": ("CE5156_x", "CE4833_x"),
}
OMEGA3 = ["lnlnca_c", "tmndnc_c", "crvnc_c"]
OMEGA6 = ["lnlc_c", "arachd_c", "adrn_c"]
FAMILY_SUBSTRATES = {
    "r1169": ("lnlncgcoa_r", "lnlncacoa_r"),
    "FAOXC2252053x": ("dcsptn1coa_x", "clpndcoa_x"),
}
EXTENDED_FAMILY_SUBSTRATES = {
    **FAMILY_SUBSTRATES,
    "r1259": ("lnlncgcoa_r", "lnlncacoa_r"),
    "FAOXC2252053m": ("dcsptn1coa_m", "clpndcoa_m"),
}
MISASSIGNED_DHA_STEPS = ("3HAD226n3m", "3HAD226n3p", "ACACT226n3m", "ACACT226n3p")
TETRACOSA_CROSSOVERS = ("RE3154C", "RE3154R", "RE3155R")


def balances(stoich, metabolites):
    delta = Counter()
    for met, coefficient in stoich.items():
        data = metabolites[met]
        delta["charge"] += coefficient * data["charge"]
        for atom, n in re.findall(r"([A-Z][a-z]?)(\d*)", data["formula"]):
            delta[atom] += coefficient * int(n or 1)
    return {k: v for k, v in sorted(delta.items()) if v}


def corrected(network, replacements=REPLACEMENTS):
    data = json.loads(MODEL.read_text())
    metabolites = {m["id"]: m for m in data["metabolites"]}
    matrix = network.s.tolil()
    for rid, (old, new) in replacements.items():
        j = network.idx[rid]
        original = network.r[j]["metabolites"]
        fixed = original.copy()
        fixed[new] = fixed.pop(old)
        if rid in REPLACEMENTS:
            assert balances(original, metabolites), rid
        assert not balances(fixed, metabolites), rid
        matrix[network.mets[old], j] = 0
        matrix[network.mets[new], j] = fixed[new]
        network.r[j]["metabolites"] = fixed
    network.s = matrix.tocsr()
    network.split = hstack((network.s, -network.s)).tocsr()


def main():
    rows = []
    candidates = [
        ("release", {}, ()),
        ("remove_six", {}, tuple(REPLACEMENTS)),
        ("correct_six", REPLACEMENTS, ()),
        ("only_two_family_substrates", FAMILY_SUBSTRATES, ()),
        ("remove_six_plus_two_family_substrates", FAMILY_SUBSTRATES, tuple(REPLACEMENTS)),
        ("correct_six_plus_two_family_substrates", {**REPLACEMENTS, **FAMILY_SUBSTRATES}, ()),
        ("diagnose_n6_to_n3", {**REPLACEMENTS, **EXTENDED_FAMILY_SUBSTRATES}, MISASSIGNED_DHA_STEPS),
        ("diagnose_both_directions", {**REPLACEMENTS, **EXTENDED_FAMILY_SUBSTRATES},
         MISASSIGNED_DHA_STEPS + TETRACOSA_CROSSOVERS),
    ]
    for model, replacements, excluded in candidates:
        net = Network()
        if replacements:
            corrected(net, replacements)
        for feed in ("none", "lnlc_e", "arachd_e", "adrn_e", "lnlnca_e", "crvnc_e"):
            allowances = GLUCOSE if feed == "none" else {**GLUCOSE, feed: 1.0}
            medium = net.medium(allowances)
            for rid in excluded:
                medium[net.idx[rid]] = 0
            for target in OMEGA3 + OMEGA6:
                bounds = medium.copy()
                objective = "audit_" + target
                bounds[net.idx[objective], 1] = 1000
                status, value, _ = net.solve(bounds, objective)
                assert status == "optimal"
                rows.append((model, feed, target, round(value, 9)))
    with (HERE / "precursor_tests.tsv").open("w", newline="") as f:
        table = csv.writer(f, delimiter="\t", lineterminator="\n")
        table.writerow(("candidate", "lipid_feed_cap_1", "demand", "maximum"))
        table.writerows(rows)


if __name__ == "__main__":
    main()
