"""Test mechanistic alternatives for five exclusions without changing the reconstruction."""
from addback_tests import ASSAYS, Assay, WorkbookNetwork, write

# Bounds follow the displayed direction in the current source workbook.
SCENARIOS = {
    "current": {},
    "NaR_kinase": {"NICRNS": (0, 1000)},
    "NaR_kinase_with_forward_NAPRT": {"NICRNS": (0, 1000), "NACPRT": (0, 1000)},
    "NaR_kinase_with_forward_PRPP_synthase": {"NICRNS": (0, 1000), "PRPPS": (0, 1000)},
    "spontaneous_P6C_ring_opening": {"AAPSAS": (-1000, 1000)},
    "spontaneous_P6C_replaces_THP2CDH": {"AAPSAS": (-1000, 1000), "THP2CDH": (0, 0)},
    "quinone_complex_II": {"r0509": (0, 1000)},
    "quinone_complex_II_replaces_free_FAD_step": {"r0509": (0, 1000), "SUCD1m": (0, 0)},
    "mitochondrial_FDXR_reduces_ferredoxin": {"HMR_7741": (-1000, 0)},
    "GPX_reduces_lipid_hydroperoxide": {"HMR_0960": (0, 1000)},
}


def main():
    network = WorkbookNetwork()
    rows = {}
    for name, bounds in SCENARIOS.items():
        settings = " | ".join(f"{rid} [{lower}, {upper}]" for rid, (lower, upper) in bounds.items())
        rows[name] = {"scenario": name, "bounds_changed_from_baseline": settings}
    for assay, (medium, target) in ASSAYS.items():
        lp = Assay(network, medium, target)
        for name, bounds in SCENARIOS.items():
            original = {}
            for reaction, (lower, upper) in bounds.items():
                variable = lp.v[lp.indices[reaction]]
                lp.model.update()
                original[reaction] = (variable.LB, variable.UB)
                lp.bounds(reaction, lower, upper)
            rows[name][assay] = lp.solve()
            for reaction, (lower, upper) in original.items():
                lp.bounds(reaction, lower, upper)
        lp.close()
    for name in ("NaR_kinase_with_forward_NAPRT", "NaR_kinase_with_forward_PRPP_synthase",
                 "spontaneous_P6C_replaces_THP2CDH"):
        assert all(rows[name][key] == 0 for key in ("sealed_ATPM", "C_free_ATPM",
                   "anoxic_glucose_ATPM", "masked_inorganic_peroxide"))
    assert rows["NaR_kinase"]["sealed_ATPM"] > 0
    assert rows["spontaneous_P6C_ring_opening"]["C_free_ATPM"] > 0
    write("biology_candidate_controls.tsv", list(rows.values()))


if __name__ == "__main__":
    main()
