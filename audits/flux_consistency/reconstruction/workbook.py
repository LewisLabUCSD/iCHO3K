"""Read the iCHO3K source workbook into sparse stoichiometry without editing it."""

import ast
import json
import re
from collections import Counter
from decimal import Decimal
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy.sparse import coo_matrix


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BOOK = ROOT / "iCHO3K/Dataset/iCHO3K.xlsx"
NOTEBOOK = ROOT / "Python/Model_builder.ipynb"
RELEASE = ROOT / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"


def records(workbook, sheet):
    values = workbook[sheet].values
    keys = next(values)
    for row in values:
        yield dict(zip(keys, row))


def stoichiometry(equation):
    sides = re.split(r"-->|<=>", equation)
    if len(sides) != 2:
        raise ValueError(equation)
    coefficients = Counter()
    for side, sign in zip(sides, (-1, 1)):
        for term in side.split("+"):
            fields = term.split()
            if not fields:
                continue
            if len(fields) > 2:
                raise ValueError(term)
            value = Decimal(fields[0]) if len(fields) == 2 else 1
            coefficients[fields[-1]] += sign * value
    return {m: v for m, v in coefficients.items() if v}


def pruning_groups():
    names = {"glucloop_reactions", "tca_affecting_reactions", "atp_loop_reactions"}
    groups = {}
    for cell in json.loads(NOTEBOOK.read_text())["cells"]:
        source = "".join(cell["source"])
        if cell["cell_type"] != "code" or not any(n + " = [" in source for n in names):
            continue
        for node in ast.parse(source).body:
            if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
                name = node.targets[0].id
                if name in names:
                    for rid in ast.literal_eval(node.value):
                        if rid in groups:
                            raise ValueError(f"Reaction on multiple removal lists: {rid}")
                        groups[rid] = name
    assert set(groups.values()) == names
    return groups


class WorkbookNetwork:
    def __init__(self):
        book = load_workbook(BOOK, read_only=True, data_only=True)
        self.metabolites = {}
        for r in records(book, "Metabolites"):
            rid = r["BiGG ID"]
            charge = r["Charge"]
            self.metabolites[rid] = {
                "id": rid, "name": r["Name"], "formula": r["Formula"],
                "charge": int(charge) if str(charge) not in {"", "None", "NaN", "nan"} else None,
                "compartment": r["Compartment"].split(" - ")[0],
            }
        self.reactions = {}
        attrs = list(records(book, "Attributes"))
        for sheet in ("Rxns", "BoundaryRxns"):
            for i, r in enumerate(records(book, sheet)):
                rid = r["Reaction"]
                a = attrs[i] if sheet == "Rxns" else r
                assert a["Reaction"] == rid and rid not in self.reactions
                self.reactions[rid] = {
                    "id": rid, "sheet": sheet, "row": i + 2, "name": r["Reaction Name"],
                    "subsystem": r["Subsystem"], "equation": r["Reaction Formula"],
                    "metabolites": stoichiometry(r["Reaction Formula"]),
                    "lower": float(a["Lower bound"]), "upper": float(a["Upper bound"]),
                }
        book.close()
        self.rid = list(self.reactions)
        used = {m for r in self.reactions.values() for m in r["metabolites"]}
        self.mid = [m for m in self.metabolites if m in used]
        assert used == set(self.mid)
        self.ri = {m: i for i, m in enumerate(self.rid)}
        self.mi = {m: i for i, m in enumerate(self.mid)}
        rows = [(self.mi[m], j, float(v)) for j, r in enumerate(self.reactions.values())
                for m, v in r["metabolites"].items()]
        i, j, v = zip(*rows)
        self.S = coo_matrix((v, (i, j)), shape=(len(self.mid), len(self.rid))).tocsc()
        self.lower = np.array([r["lower"] for r in self.reactions.values()])
        self.upper = np.array([r["upper"] for r in self.reactions.values()])
        self.boundary = np.array([len(r["metabolites"]) == 1 for r in self.reactions.values()])
        assert np.all(self.lower <= self.upper)
        assert np.all(self.lower[~self.boundary] <= 0) and np.all(self.upper[~self.boundary] >= 0)
        assert all(next(iter(r["metabolites"].values())) < 0
                   for j,r in enumerate(self.reactions.values()) if self.boundary[j])

    def verify_release(self):
        release = json.loads(RELEASE.read_text(), parse_float=Decimal)
        for m in release["metabolites"]:
            s = self.metabolites[m["id"]]
            assert all(m.get(k) == s.get(k) for k in ("name", "formula", "charge", "compartment")), m["id"]
        for r in release["reactions"]:
            s = self.reactions[r["id"]]
            assert r["metabolites"] == s["metabolites"], r["id"]
            if not self.boundary[self.ri[r["id"]]]:
                assert (s["lower"], s["upper"]) == (r["lower_bound"], r["upper_bound"]), r["id"]
        return {r["id"] for r in release["reactions"]}
