"""Test candidate peroxisomal chemistry in memory with all 127 builder exclusions in force."""
import gurobipy as gp

from addback_tests import Assay, WorkbookNetwork, write


def repair_first_step(lp):
    # Couple both columns through a new, mass-balanced (2E,9Z,12Z,15Z)-C18:4-CoA pool.
    # The new species has no exchange or demand.
    substrate = lp.model.getConstrs()[lp.net.mi["lnlncacoa_x"]]
    oxidase = lp.v[lp.indices["ACOAD183n3p"]]
    hydratase = lp.v[lp.indices["3HAD183n3p"]]
    lp.model.chgCoeff(substrate, oxidase, -1.)
    lp.model.chgCoeff(substrate, hydratase, 0.)
    lp.model.addConstr(oxidase - hydratase == 0, name="trans2_alpha_linolenoyl_CoA_x")


def main():
    net = WorkbookNetwork()
    variants = [
        ("current", False, False),
        ("oxidase_and_hydratase_repaired", True, False),
        ("redox_isomerase_excluded", False, True),
        ("both_repairs", True, True),
    ]
    rows = []
    for variant, edit_ox, edit_iso in variants:
        for medium, feed in (("inorganic", None), ("glucose_and_ALA", "EX_lnlnca_e"),
                             ("glucose_and_palmitate", "EX_hdca_e")):
            lp = Assay(net, "inorganic")
            if edit_ox:
                repair_first_step(lp)
            if edit_iso:
                # The released DDCI142n6p already supports the cofactor-independent isomerization.
                lp.bounds("HMR_3316", 0., 0.)
            if feed:
                lp.bounds("EX_glc_e", -10., 1000.)
                lp.bounds("EX_nh4_e", -1000., 1000.)
                lp.bounds(feed, -1., 1000.)
            tests = [
                ("extracellular_H2O2", "EX_h2o2_e"),
                ("ALA_oxidase", "ACOAD183n3p"),
                ("ALA_thiolase", "ACACT183n3p"),
            ]
            for name, rid in tests:
                lp.model.setObjective(lp.v[lp.indices[rid]], gp.GRB.MAXIMIZE)
                rows.append(dict(variant=variant, medium=medium, assay=name, maximum=lp.solve()))
            if medium == "glucose_and_ALA" and variant == "both_repairs":
                # Distinguish difficulty disposing of a chain-shortening product from faulty chemistry.
                # Remove the free fatty acid while recycling CoA; a whole-acyl-CoA drain
                # could itself become infeasible through depletion of compartmental CoA.
                cons = lp.model.getConstrs()
                terms = {"hexdtrcoa_x": -1., "h2o_x": -1., "coa_x": 1., "h_x": 1.}
                col = gp.Column(list(terms.values()), [cons[net.mi[k]] for k in terms])
                sink = lp.model.addVar(lb=0., ub=1000., column=col, name="C16_3_hydrolysis_and_fatty_acid_demand")
                lp.model.setObjective(sink, gp.GRB.MAXIMIZE)
                for uptake in (1., 0.):
                    lp.bounds(feed, -uptake, 1000.)
                    rows.append(dict(variant=variant, medium=medium if uptake else "glucose_without_ALA",
                                     assay="C16_3_demand_recycling_CoA", maximum=lp.solve()))
                # Deliver the free precursor to the peroxisome to bypass plasma/organellar transport.
                lp.model.addVar(lb=0., ub=1., column=gp.Column([1.], [cons[net.mi["lnlnca_x"]]]),
                                name="ALA_to_peroxisome")
                rows.append(dict(variant=variant, medium="glucose_and_direct_peroxisomal_ALA",
                                 assay="C16_3_demand_recycling_CoA", maximum=lp.solve()))
            lp.close()
    write("peroxide_followup.tsv", rows)


if __name__ == "__main__":
    main()
