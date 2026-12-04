"""Shared steady-state linear programs for the iCHO3K audit (no model writes)."""
import csv
import hashlib
import json
import os
from pathlib import Path

import gurobipy as gp
import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
PARTS = Path(os.environ.get("ICHO3K_AUDIT_PARTS", HERE))
ROOT = HERE.parents[2]
MODEL = ROOT / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"
PRODUCER = MODEL.with_name("iCHO3K_cho_prod_generic_unblocked.json")
ACTIVE = 1e-7
INORGANIC = {"EX_h2o_e", "EX_h_e", "EX_o2_e", "EX_hco3_e", "EX_so4_e", "EX_pi_e"}
DIRECTION_MEDIA = ("closed", "distributed", "open")
DRAIN_MEDIA = ("closed", "inorganic_oxic", "inorganic_anoxic", "carbon_free_oxic")


def write_table(name, columns, rows):
    with (HERE / name).open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


class Network:
    def __init__(self):
        data = json.loads(MODEL.read_bytes())
        producer = json.loads(PRODUCER.read_bytes())
        self.rx = data["reactions"]
        self.met = data["metabolites"]
        self.rid = [r["id"] for r in self.rx]
        self.mid = [m["id"] for m in self.met]
        self.ri = {k: i for i, k in enumerate(self.rid)}
        self.mi = {k: i for i, k in enumerate(self.mid)}
        self.boundary = np.array([len(r["metabolites"]) == 1 for r in self.rx])
        # Equality of both feasible regions; their biomass objectives may differ.
        assert data["metabolites"] == producer["metabolites"]
        for a, b in zip(self.rx, producer["reactions"]):
            for k in ("id", "metabolites", "lower_bound", "upper_bound"):
                assert a[k] == b[k]
        assert len(self.rx) == len(producer["reactions"])
        ijv = [
            (self.mi[k], j, c) for j, r in enumerate(self.rx) for k, c in r["metabolites"].items()
        ]
        i, j, v = zip(*ijv)
        self.S = sparse.coo_matrix((v, (i, j)), shape=(len(self.met), len(self.rx))).tocsr()
        self.hash = hashlib.sha256(MODEL.read_bytes()).hexdigest()

    def bounds(self, medium):
        low = np.array([r["lower_bound"] for r in self.rx], dtype=float)
        up = np.array([r["upper_bound"] for r in self.rx], dtype=float)
        assert np.all(low <= 0) and np.all(up >= 0)
        allowed = INORGANIC.copy()
        if medium == "inorganic_anoxic":
            allowed.remove("EX_o2_e")
        if medium == "carbon_free_oxic":
            allowed.remove("EX_hco3_e")
        for j in np.flatnonzero(self.boundary):
            rid = self.rid[j]
            if medium == "distributed":
                continue
            if medium == "closed":
                low[j] = up[j] = 0
            elif medium == "open":
                # Match builder before find_blocked_reactions.
                if rid.startswith(("EX_", "SK_")):
                    low[j], up[j] = -1000, 1000
                elif rid.startswith("DM_"):
                    low[j], up[j] = 0, 1000
                else:
                    raise ValueError(rid)
            elif medium in DRAIN_MEDIA:
                # Preserve secretion. These exports use negative coefficients for all boundaries.
                assert next(iter(self.rx[j]["metabolites"].values())) < 0
                if rid not in allowed:
                    low[j] = 0
            else:
                raise ValueError(medium)
        return low, up


class LP:
    def __init__(self, net, medium):
        self.net = net
        self.env = gp.Env(empty=True)
        self.env.setParam("OutputFlag", 0)
        self.env.start()
        self.model = gp.Model(env=self.env)
        m = self.model
        m.Params.Method = 0  # changes in objective preserve primal feasibility
        m.Params.Threads = 1
        m.Params.FeasibilityTol = 1e-9
        m.Params.OptimalityTol = 1e-9
        self.lo, self.hi = net.bounds(medium)
        self.x = m.addMVar(len(net.rx), lb=self.lo, ub=self.hi)
        m.addMConstr(net.S, self.x, "=", np.zeros(len(net.met)))
        m.ModelSense = gp.GRB.MAXIMIZE
        m.update()
        self.v = m.getVars()
        self.bal = m.getConstrs()
        self.aux = None

    def close(self):
        self.model.dispose()
        self.env.dispose()

    def solve(self):
        self.model.optimize()
        if self.model.Status != gp.GRB.OPTIMAL:
            # Long warm-start sequences can accumulate numerical error. A fresh
            # dual-simplex basis checks the unchanged problem independently.
            original_method = self.model.Params.Method
            self.model.reset()
            self.model.Params.Method = 1
            self.model.optimize()
            self.model.Params.Method = original_method
        if self.model.Status != gp.GRB.OPTIMAL:
            raise RuntimeError(f"Gurobi status {self.model.Status}")
        return self.model.ObjVal

    def probe(self, stoich, name):
        col = gp.Column(list(stoich.values()), [self.bal[self.net.mi[k]] for k in stoich])
        return self.model.addVar(lb=0, ub=1000, name=name, column=col)

    def min_flux(self, target, direction, requested):
        """Return a minimum unweighted L1 witness at fixed target flux."""
        m = self.model
        orig_lo, orig_hi = target.LB, target.UB
        if self.aux is None:
            self.aux = m.addMVar(len(self.v), lb=0)
            m.addConstr(self.aux >= self.x)
            m.addConstr(self.aux >= -self.x)
        target.LB = target.UB = direction * requested
        m.setObjective(self.aux.sum(), gp.GRB.MINIMIZE)
        value = self.solve()
        flux = self.x.X.copy()
        target.LB, target.UB = orig_lo, orig_hi
        m.setObjective(0, gp.GRB.MAXIMIZE)
        return value, flux
