"""Biologically motivated add-backs and direction/replacement alternatives in the curated full source."""
from addback_tests import ASSAYS, Assay, WorkbookNetwork, write

# Signs always refer to the workbook equation, not the enzyme name.
DIRECTIONS = {
    "HMR_7741": -1, "HMR_0960": 1, "RE3104R": 1, "RE3476C": 1,
    "r0193": 1, "RE0383C": -1, "GLYCLm": 1, "HMR_0293": 1,
}
OTHER_NETS = ["NICRNS", "ARD", "ABUTDm", "MACACI", "r0085"]


def main():
    net = WorkbookNetwork()
    groups = {rid + "_selected_direction": ({rid: sign}, []) for rid, sign in DIRECTIONS.items()}
    for rid in OTHER_NETS:
        groups[rid] = ({rid: 1}, [])
    groups["five_supported_forward_nets"] = (dict.fromkeys(OTHER_NETS, 1), [])
    groups["glutamine_transamination_and_hydrolysis"] = ({"r0156": 1, "r0085": 1}, [])
    groups["quinone_linked_SDH_addition"] = ({"r0509": 1}, [])
    groups["quinone_linked_SDH_replaces_SUCD1m"] = ({"r0509": 1}, ["SUCD1m"])
    groups["BCKDH_leucine_isoleucine_and_2oxoadipate"] = (
        {"OIVD1m": 1, "OIVD3m": 1, "2OXOADOXm": 1}, [])
    rows = {name: dict(variant=name, restored=" | ".join(r + (" forward" if sign == 1 else " reverse")
            for r, sign in dirs.items()), additionally_masked=" | ".join(closed)) for name, (dirs, closed) in groups.items()}
    for test, (medium, target) in ASSAYS.items():
        lp = Assay(net, medium, target)
        for name, (dirs, closed) in groups.items():
            lp.set_group(dirs)
            for rid, sign in dirs.items():
                j = net.ri[rid]
                low = max(0., net.lower[j]) if sign == 1 else net.lower[j]
                high = net.upper[j] if sign == 1 else min(0., net.upper[j])
                assert low < high
                lp.bounds(rid, low, high)
            for rid in closed:
                lp.bounds(rid, 0., 0.)
            rows[name][test] = lp.solve()
            for rid in closed:
                j = net.ri[rid]
                lp.bounds(rid, lp.lo[j], lp.hi[j])
        lp.close()
    write("directional_candidates.tsv", list(rows.values()))


if __name__ == "__main__":
    main()
