"""Enumerate all deletion sets within the six flagged C22/C24 equations."""

import csv
import itertools
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "phenotypes"))
from audit_phenotypes import GLUCOSE, Network


REACTIONS = ("FAE224", "HACD224", "3HAD224n6m", "3HAD224n6p", "ACACT224n6m", "ACACT224n6p")
PRODUCTS = {"ALA": "lnlnca_c", "EPA": "tmndnc_c", "DHA": "crvnc_c"}
THRESHOLD = 1e-7


def product_maxima(network, allowances, removed):
    bounds = network.medium(allowances)
    for reaction in removed:
        bounds[network.idx[reaction]] = 0
    maxima = {}
    for name, metabolite in PRODUCTS.items():
        target = "audit_" + metabolite
        index = network.idx[target]
        bounds[index, 1] = 1000
        status, value, flux = network.solve(bounds, target)
        assert status == "optimal"
        assert np.max(np.abs(network.s @ flux)) < THRESHOLD
        assert np.max(np.maximum(bounds[:, 0] - flux, flux - bounds[:, 1])) < THRESHOLD
        maxima[name] = max(value, 0.0)
        bounds[index, 1] = 0
    return maxima


def main():
    network = Network()
    subsets = [s for n in range(len(REACTIONS) + 1) for s in itertools.combinations(REACTIONS, n)]
    rows = []
    passing = []
    for subset in subsets:
        maxima = product_maxima(network, GLUCOSE, subset)
        cleared = all(v <= THRESHOLD for v in maxima.values())
        if cleared:
            passing.append(subset)
        rows.append({"n_removed":len(subset), "removed":"|".join(subset), **maxima, "all_zero":int(cleared)})
    minimum = min(map(len, passing))
    minimal_sets = [s for s in passing if len(s) == minimum]
    controls = []
    for subset in dict.fromkeys([(), *minimal_sets, REACTIONS]):
        for label, allowances in (
            ("glucose", GLUCOSE),
            ("glucose_plus_ALA", {**GLUCOSE, "lnlnca_e":1}),
            ("glucose_plus_linoleate", {**GLUCOSE, "lnlc_e":1}),
        ):
            maxima = product_maxima(network, allowances, subset)
            controls.append({"medium":label, "removed":"|".join(subset), **maxima})
    for filename, table in (("lipid_subsets.tsv", rows), ("precursor_controls.tsv", controls)):
        with (HERE / filename).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=table[0], delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)
    print("Minimum size:", minimum, "smallest sets:", minimal_sets)


if __name__ == "__main__":
    main()
