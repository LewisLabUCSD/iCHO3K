"""Verify peroxide and chain-shortening controls on the full workbook after builder exclusions.

All organic inputs start closed. Named uptake limits, in mmol/gDW/h, apply to one
assay at a time. Intraperoxisomal delivery and CoA-recycling product demands are
temporary diagnostic columns. Native pathway objectives require native product disposal.
"""
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix, hstack

HERE = Path(__file__).resolve().parent
for folder in ("conditions", "reconstruction", "minimal_changes/lipid"):
    sys.path.insert(0, str(HERE.parent / folder))
from audit_conditions import INORGANICS, solve, write_table
from check_lipid_edits import balances
from workbook import WorkbookNetwork, pruning_groups


def main():
    net = WorkbookNetwork()
    # ETF's protein moiety R occurs identically on both sides of the mitochondrial reaction.
    steps = ["HMR_3057", "HMR_3058", "HMR_3059", "ACACT9p", "FAOXC260240x",
             "DDCI142n6p", "LNLNCACPT2", "FACOAL1832x", "HMR_3426"]
    steps += [f"{enzyme}183n3{suffix}" for suffix in ("p", "m")
              for enzyme in ("ACOAD", "3HAD", "3HDH", "ACACT")]
    for rid in steps:
        residual = balances(net.reactions[rid]["metabolites"], net.metabolites)
        if residual:
            raise ValueError(f"{rid} is unbalanced: {residual}")

    probes = {"direct_ALA_x": {"lnlnca_x": 1}}
    for c in ("m", "x"):
        # Hydrolyze the thioester and remove the free C16:3 fatty acid, recycling CoA.
        probes["C16_3_demand_" + c] = {f"hexdtrcoa_{c}": -1, f"h2o_{c}": -1,
                                      f"coa_{c}": 1, f"h_{c}": 1}
    entries = [(net.mi[met], column, amount) for column, terms in enumerate(probes.values())
               for met, amount in terms.items()]
    rows, cols, data = zip(*entries)
    extra = coo_matrix((data, (rows, cols)), shape=(len(net.mid), len(probes)))
    matrix = hstack((net.S, extra), format="csc")
    ids = {rid: j for j, rid in enumerate([*net.rid, *probes])}
    base = np.column_stack((net.lower, net.upper))
    base[net.boundary] = (0, 1000)
    for rid in INORGANICS:
        base[ids[rid], 0] = -1000
    for rid in pruning_groups():
        base[ids[rid]] = (0, 0)
    base = np.vstack((base, np.zeros((len(probes), 2))))
    results = []

    def check(medium, bounds, target, expected=None, cap=None):
        bounds = bounds.copy()
        if cap is not None:
            bounds[ids[target], 1] = cap
        opt = solve(matrix, bounds, ids[target])
        if not opt.success:
            raise RuntimeError(f"{medium}, {target}: {opt.message}")
        maximum = opt.x[ids[target]]
        largest_residual = np.max(np.abs(matrix @ opt.x))
        bound_violation = max(np.max(bounds[:, 0] - opt.x), np.max(opt.x - bounds[:, 1]))
        if max(largest_residual, bound_violation) > 1e-7:
            raise ValueError(f"Invalid solution for {medium}, {target}")
        if expected is not None and abs(maximum - expected) > 1e-7:
            raise ValueError(f"{medium}, {target}: expected {expected}, got {maximum}")
        results.append(dict(medium=medium, target=target, assay_flux_cap="" if cap is None else cap,
                            maximum=f"{0 if abs(maximum) < 1e-7 else maximum:.9g}"))

    check("inorganic", base, "EX_h2o2_e", 0)
    check("inorganic", base, "ACACT9p", 0)
    glucose = base.copy()
    glucose[ids["EX_glc_e"], 0] = -10
    glucose[ids["EX_nh4_e"], 0] = -1000
    external = glucose.copy()
    external[ids["EX_lnlnca_e"], 0] = -1
    internal = glucose.copy()
    internal[ids["direct_ALA_x"], 1] = 1
    for medium, bounds, expected_m, expected_x in (
        ("glucose_10", glucose, 0, 0),
        # The organellar uptake gap is an observation, so a later supported transporter may improve it.
        ("glucose_10_and_extracellular_ALA_1", external, 1, None),
        ("glucose_10_and_direct_peroxisomal_ALA_1", internal, 0, 1),
    ):
        for c, suffix, expected in (("m", "m", expected_m), ("x", "p", expected_x)):
            for enzyme in ("ACOAD", "ACACT"):
                check(medium, bounds, enzyme + "183n3" + suffix, expected)
            check(medium, bounds, "C16_3_demand_" + c, expected, cap=1000)

    c26 = base.copy()
    c26[ids["EX_hexc_e"], 0] = -1
    # Recycling and re-elongation can increase gross flux. Ask only whether one unit
    # can pass through the retained oxidase and thiolase with native downstream disposal.
    for rid in ("HMR_3057", "ACACT9p", "EX_h2o2_e"):
        check("extracellular_hexacosanoate_1", c26, rid, 1, cap=1)
    write_table(HERE / "fatty_acid_controls.tsv", results)


if __name__ == "__main__":
    main()
