"""Check named n-6/n-3 intermediates against the adjacent elongation and oxidation routes."""
import csv
import sys
from pathlib import Path

from scipy.sparse import hstack

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "phenotypes"))
from audit_phenotypes import GLUCOSE, Network


N6 = ["FAE224", "HACD224", "3HAD224n6m", "3HAD224n6p", "ACACT224n6m", "ACACT224n6p"]
CROSS_HYDRATION = ["3HAD226n3m", "3HAD226n3p"]
CROSS_THIOLYSIS = ["ACACT226n3m", "ACACT226n3p"]
CASES = {
    "release": (False, []),
    "suppress_six": (False, N6),
    "replace_six": (True, []),
    "replace_six_suppress_hydration_pair": (True, CROSS_HYDRATION),
    "replace_six_suppress_thiolysis_pair": (True, CROSS_THIOLYSIS),
    "replace_six_suppress_four_crossovers": (True, CROSS_HYDRATION + CROSS_THIOLYSIS),
    "suppress_six_and_four_crossovers": (False, N6 + CROSS_HYDRATION + CROSS_THIOLYSIS),
}


def run():
    rows = []
    witness = []
    for case, (replace, remove) in CASES.items():
        net = Network()
        if replace:
            matrix = net.s.tolil()
            for rid in N6:
                column = net.idx[rid]
                for old, value in net.r[column]["metabolites"].items():
                    base, compartment = old.rsplit("_", 1)
                    replacement = {"CE5156": "CE4833", "CE5157": "CE4831"}.get(base)
                    if replacement:
                        matrix[net.mets[old], column] = 0
                        matrix[net.mets[replacement + "_" + compartment], column] = value
            net.s = matrix.tocsr()
            net.split = hstack((net.s, -net.s)).tocsr()
        for feed in ["none", "lnlc_e", "arachd_e", "adrn_e", "lnlnca_e"]:
            medium = GLUCOSE.copy()
            if feed != "none":
                assert feed in net.boundaries.values(), feed
                medium[feed] = 1
            for product in ["lnlnca_c", "tmndnc_c", "crvnc_c"]:
                bounds = net.medium(medium)
                for rid in remove:
                    bounds[net.idx[rid]] = 0
                target = "audit_" + product
                bounds[net.idx[target], 1] = 1000
                trace = case == "replace_six_suppress_four_crossovers" and feed == "lnlc_e" and product == "tmndnc_c"
                _, score, flux = net.solve(bounds, target, trace)
                if trace:
                    for i, value in enumerate(flux):
                        if abs(value) > 1e-7:
                            witness.append({"reaction": net.r[i]["id"], "flux": round(value, 9)})
                rows.append({"case": case, "feed_added_to_glucose": feed,
                             "product": product, "max_flux": round(score, 9)})
    with (HERE / "lipid_family_controls.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (HERE / "linoleate_to_EPA.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, witness[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(witness)


if __name__ == "__main__":
    run()
