"""Enumerate four-reaction closed cycles with IDH3 at +1 and IDH2 at −1."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODELS = HERE.parents[2] / "iCHO3K/Model"


def key(terms):
    return tuple(sorted((met, value) for met, value in terms.items() if value))


def signed(terms, sign):
    return {met: sign * value for met, value in terms.items()}


def cycles(path):
    reactions = {r["id"]: r for r in json.loads(path.read_bytes())["reactions"]}
    needed = Counter()
    for rid, flux in (("ICDHxm", 1), ("ICDHyrm", -1)):
        r = reactions[rid]
        assert r["lower_bound"] <= flux <= r["upper_bound"]
        needed.subtract(signed(r["metabolites"], flux))
    directions = {}
    by_column = defaultdict(list)
    for rid, r in reactions.items():
        if rid in ("ICDHxm", "ICDHyrm") or len(r["metabolites"]) == 1:
            continue
        for sign in (-1, 1):
            if r["lower_bound"] <= sign <= r["upper_bound"]:
                column = signed(r["metabolites"], sign)
                directions[rid, sign] = column
                by_column[key(column)].append((rid, sign))
    found = []
    for first, column in directions.items():
        complement = needed.copy()
        complement.subtract(column)
        for second in by_column.get(key(complement), ()):
            if first[0] < second[0]:
                found.append((*first, *second))
    return sorted(found)


if __name__ == "__main__":
    generic = cycles(MODELS / "iCHO3K_cho_generic_unblocked.json")
    assert generic == cycles(MODELS / "iCHO3K_cho_prod_generic_unblocked.json")
    with (HERE / "idh_cycles.tsv").open("w", newline="") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        table.writerow(["ICDHxm", "ICDHyrm", "partner_1", "flux_1", "partner_2", "flux_2"])
        table.writerows((1, -1, *row) for row in generic)
