"""Trace two independent n−6→n−3 crossovers in the released network."""

import csv
from pathlib import Path

import numpy as np

from lipid_subsets import GLUCOSE, REACTIONS, THRESHOLD, Network, product_maxima

HERE = Path(__file__).resolve().parent
ADDITIONAL = ("r1169", "FAOXC2252053x")
LINOLEATE = {**GLUCOSE, "lnlc_e":1}
LINOLENATE = {**GLUCOSE, "lnlnca_e":1}


def write(name, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    net = Network()
    records = []
    for core in ((), ("HACD224", "ACACT224n6p"), REACTIONS):
        for extra in ((), (ADDITIONAL[0],), (ADDITIONAL[1],), ADDITIONAL):
            for medium, allowances in (("glucose",GLUCOSE), ("glucose_plus_linoleate",LINOLEATE),
                                       ("glucose_plus_ALA",LINOLENATE)):
                values = product_maxima(net, allowances, core + extra)
                records.append({"core_removals":"|".join(core), "extra_removals":"|".join(extra),
                                "medium":medium, **values})
    write("linoleate_controls.tsv", records)
    witnesses = []
    for extra in ((), (ADDITIONAL[0],)):
        bounds = net.medium(LINOLEATE)
        for r in REACTIONS + extra:
            bounds[net.idx[r]] = 0
        target = "audit_lnlnca_c"
        bounds[net.idx[target], 1] = 1000
        status, value, flux = net.solve(bounds, target, parsimonious=True)
        assert status == "optimal" and abs(value - 1) < THRESHOLD
        assert np.max(np.abs(net.s @ flux)) < THRESHOLD
        for j in np.flatnonzero(np.abs(flux) > THRESHOLD):
            r = net.r[j]
            witnesses.append({"extra_removals":"|".join(extra), "reaction":r["id"],
                              "name":r.get("name",""), "flux":flux[j], "equation":str(r["metabolites"])})
    write("linoleate_witness.tsv", witnesses)


if __name__ == "__main__":
    main()
