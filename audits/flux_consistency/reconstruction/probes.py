"""Compare energy and glucose production before and after each builder pruning step."""

import csv
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, hstack

from workbook import HERE, WorkbookNetwork, pruning_groups

sys.path.insert(0, str(HERE.parent / "cycles"))
from network_lp import INORGANIC


def test_stages(network, retained, groups):
    n = len(network.rid)
    # An added irreversible drain for cytosolic D-glucose, available in every stage.
    drain = coo_matrix(([-1], ([network.mi["glc_D_c"]], [0])), shape=(len(network.mid), 1))
    matrix = hstack([network.S, drain], format="csc")
    stages = [
        ("full_workbook", set(network.rid)),
        ("after_glucose_list", {r for r in network.rid if groups.get(r) != "glucloop_reactions"}),
        ("after_glucose_and_tca_lists", {r for r in network.rid if groups.get(r) not in
                                         {"glucloop_reactions", "tca_affecting_reactions"}}),
        ("after_all_explicit_lists", set(network.rid) - groups.keys()),
        ("released_reactions", retained),
    ]
    media = {"sealed": set(), "inorganic_oxic": INORGANIC,
             "inorganic_anoxic": INORGANIC - {"EX_o2_e"},
             "zero_carbon_oxic": INORGANIC - {"EX_hco3_e"}}
    rows = []
    for stage, active in stages:
        for medium, imports in media.items():
            lo, hi = network.lower.copy(), network.upper.copy()
            lo[network.boundary] = 0
            hi[network.boundary] = 0 if medium == "sealed" else 1000
            for rid in imports:
                lo[network.ri[rid]] = -1000
            deleted = [i for i, rid in enumerate(network.rid) if rid not in active]
            lo[deleted] = hi[deleted] = 0
            for target, j in (("ATPM", network.ri["ATPM"]), ("glc_D_c_demand", n)):
                objective = np.zeros(n + 1)
                objective[j] = -1
                # Close the added drain during the ATP objective.
                bounds = np.column_stack([np.r_[lo, 0], np.r_[hi, 1000 if j == n else 0]])
                result = linprog(objective, A_eq=matrix, b_eq=np.zeros(matrix.shape[0]),
                                 bounds=bounds, method="highs",
                                 options={"primal_feasibility_tolerance": 1e-9,
                                          "dual_feasibility_tolerance": 1e-9})
                if not result.success:
                    raise RuntimeError((stage, medium, target, result.message))
                residual = np.max(np.abs(matrix @ result.x))
                assert residual < 1e-7
                value = result.x[j]
                rows.append([stage, len(active), medium, target, f"{value:.12g}", f"{residual:.5g}"])
    with (HERE / "pruning_probes.tsv").open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["stage", "reaction_count", "medium", "objective", "maximum",
                         "max_abs_Sv_residual"])
        writer.writerows(rows)


if __name__ == "__main__":
    network = WorkbookNetwork()
    test_stages(network, network.verify_release(), pruning_groups())
