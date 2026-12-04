"""Test builder section 2.1 exclusions on the unpruned current workbook, in memory.

Run with Python, openpyxl, NumPy, SciPy and a licensed gurobipy. See lp_methods.md.
"""
from collections import OrderedDict
import csv
import hashlib
from pathlib import Path
import sys

import gurobipy as gp
import numpy as np
from scipy.sparse import coo_matrix, hstack

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "reconstruction"))
sys.path.insert(0, str(HERE.parent / "conditions"))
from workbook import BOOK, RELEASE, WorkbookNetwork, pruning_groups
from audit_conditions import INORGANICS, SINKS, condition_rows, scenario_bounds

TOL = 1e-7
GROUPS = pruning_groups()
BYPASSES = ("ACOAD183n3p", "HMR_3316")
ASSAYS = OrderedDict([
    ("sealed_ATPM", ("sealed", "ATPM")),
    ("sealed_glucose", ("sealed", "audit_glucose_c")),
    ("C_free_glucose_export", ("carbon_free", "EX_glc_e")),
    ("C_free_ATPM", ("carbon_free", "ATPM")),
    ("anoxic_glucose_ATPM", ("anoxic_glucose", "ATPM")),
    ("inorganic_peroxide", ("inorganic", "EX_h2o2_e")),
    ("masked_inorganic_peroxide", ("inorganic_masked", "EX_h2o2_e")),
    ("linoleate_to_EPA", ("linoleate", "audit_EPA_c")),
    ("ALA_to_arachidonate", ("ALA", "audit_AA_c")),
    ("WT_U1_growth", ("WT", "biomass_cho")),
])
CONTROL = list(ASSAYS)[:-1]
CHECK = [k for k in CONTROL if k != "inorganic_peroxide"]
SYNTHETIC = {"audit_glucose_c":"glc_D_c", "audit_EPA_c":"tmndnc_c", "audit_AA_c":"arachd_c"}

def write(name, rows):
    with (HERE / name).open("w", newline="") as f:
        w=csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def number(v):
    return float(format(v, ".10g")) if abs(v)>TOL else 0.0

def medium_bounds(net, medium):
    low, high = net.lower.copy(), net.upper.copy()
    low[net.boundary] = 0.
    high[net.boundary] = 1000.
    if medium in ("sealed","anoxic_glucose"):
        high[net.boundary] = 0.
    if medium == "open":
        for j in np.flatnonzero(net.boundary):
            if net.rid[j].startswith(("EX_","SK_")): low[j] = -1000
    elif medium == "anoxic_glucose":
        for rid in ("EX_h_e","EX_h2o_e"):
            low[net.ri[rid]], high[net.ri[rid]] = -1000,1000
        low[net.ri["EX_glc_e"]] = -10
        high[net.ri["EX_co2_e"]] = 1000
    elif medium in ("carbon_free","inorganic","inorganic_masked","linoleate","ALA","WT"):
        for rid in INORGANICS:
            if medium != "carbon_free" or rid != "EX_hco3_e": low[net.ri[rid]] = -1000.
        if medium == "inorganic_masked":
            for rid in BYPASSES: low[net.ri[rid]] = high[net.ri[rid]] = 0.
        if medium in ("linoleate","ALA"):
            low[net.ri["EX_nh4_e"]] = -1000
            low[net.ri["EX_glc_e"]] = -10
            rid = "EX_lnlc_e" if medium == "linoleate" else "EX_lnlnca_e"
            low[net.ri[rid]] = -1
        if medium == "WT":
            for rid in SINKS: low[net.ri[rid]]=-0.001
            low[net.ri["ATPM"]] = 8.5
            row=next(r for line,r in condition_rows() if (line,r["Batch ID"],r["Interval"])==("WT","U1","P2 to P4"))
            rates={k:float(v) for k,v in row.items() if k.startswith("EX_") and k!="EX_etoh_e"}
            b=scenario_bounds(np.column_stack([low,high]), net.ri, rates, "measured_lb")
            low,high=b[:,0],b[:,1]
    elif medium != "sealed":
        raise KeyError(medium)
    return low,high

class Assay:
    def __init__(self, net, medium, target=None):
        self.net,self.medium=net,medium
        self.names=[*net.rid,*SYNTHETIC]
        self.indices={name:j for j,name in enumerate(self.names)}
        probes=coo_matrix(([-1.]*len(SYNTHETIC),
                            ([net.mi[m] for m in SYNTHETIC.values()],range(len(SYNTHETIC)))),
                           shape=(len(net.mid),len(SYNTHETIC))).tocsc()
        self.matrix=hstack([net.S,probes],format="csr")
        lo,hi=medium_bounds(net,medium)
        ext=[1000 if r==target else 0 for r in SYNTHETIC]
        self.lo=np.r_[lo,np.zeros(len(ext))]
        self.hi=np.r_[hi,ext]
        self.env=gp.Env(empty=True)
        self.env.setParam("OutputFlag",0)
        self.env.start()
        self.model=gp.Model(env=self.env)
        self.model.Params.Method=1
        self.model.Params.Threads=1
        self.model.Params.FeasibilityTol=self.model.Params.OptimalityTol=1e-9
        self.x=self.model.addMVar(len(self.names),lb=self.lo,ub=self.hi)
        self.model.addMConstr(self.matrix,self.x,"=",np.zeros(len(net.mid)))
        self.model.ModelSense=gp.GRB.MAXIMIZE
        self.model.update()
        self.v=self.model.getVars()
        self.active=set(GROUPS)
        self.set_group(set())
        if target is not None: self.model.setObjective(self.v[self.indices[target]],gp.GRB.MAXIMIZE)
        self.target=target

    def bounds(self,r,l,h):
        v=self.v[self.indices[r]]
        v.LB=l
        v.UB=h

    def set_group(self,rs):
        rs=set(rs)
        for r in self.active-rs:self.bounds(r,0,0)
        for r in rs-self.active:
            j=self.indices[r]
            self.bounds(r,self.lo[j],self.hi[j])
        self.active=rs

    def solve(self):
        self.model.optimize()
        if self.model.Status != gp.GRB.OPTIMAL or self.model.ConstrVio>1e-7 or self.model.BoundVio>1e-7:
            self.model.reset()
            self.model.optimize()
        if self.model.Status!=gp.GRB.OPTIMAL:
            raise RuntimeError((self.medium,self.target,self.active,self.model.Status))
        assert max(self.model.ConstrVio,self.model.BoundVio)<TOL
        return number(self.model.ObjVal)

    def optimize(self,ids):
        self.set_group(ids)
        return self.solve()

    def flux_range(self,r):
        v=self.v[self.indices[r]]
        self.model.setObjective(v,gp.GRB.MINIMIZE)
        low=self.solve()
        self.model.setObjective(v,gp.GRB.MAXIMIZE)
        return low,self.solve()

    def minimal_set(self,pool):
        """Inclusion-minimal example within the pool; repeats solves without each member."""
        if self.optimize(pool)<=TOL: return []
        x=self.x.X
        keep=[r for r in pool if abs(x[self.indices[r]])>TOL]
        if self.optimize(keep)<=TOL: keep=list(pool)
        for r in keep.copy():
            trial=[x for x in keep if x!=r]
            if self.optimize(trial)>TOL: keep=trial
        assert self.optimize(keep)>TOL
        for r in keep:
            assert self.optimize(set(keep)-{r})<=TOL
        return keep

    def parsimonious(self,group):
        self.set_group(group)
        j=self.indices[self.target]
        ub=self.solve()
        assert ub>0
        flux=min(1.,ub)
        self.v[j].LB=self.v[j].UB=flux
        y=self.model.addMVar(len(self.v),lb=0)
        c1=self.model.addConstr(y>=self.x)
        c2=self.model.addConstr(y>=-self.x)
        self.model.setObjective(y.sum(),gp.GRB.MINIMIZE)
        self.solve()
        x=self.x.X
        assert max(abs(self.matrix@x))<TOL
        self.model.remove(c1)
        self.model.remove(c2)
        self.model.remove(y)
        self.bounds(self.target,self.lo[j],self.hi[j])
        self.model.setObjective(self.v[j],gp.GRB.MAXIMIZE)
        return flux,[(r,number(v)) for r,v in zip(self.names,x) if abs(v)>TOL]

    def close(self):
        self.model.dispose()
        self.env.dispose()

def test_panel(net,retained,subsets):
    rows={label:dict(scenario=label,n_addbacks=len(rs),reaction_ids="|".join(rs)) for label,rs in subsets.items()}
    removed=set(net.rid)-retained
    interactions=[]
    witnesses=[]
    singles={r:{"reaction":r,"list":GROUPS[r]} for r in GROUPS}
    for label,(medium,target) in ASSAYS.items():
        lp=Assay(net,medium,target)
        for r in removed:lp.bounds(r,0,0)
        release=lp.solve()
        for r in removed-set(GROUPS):
            j=lp.indices[r]
            lp.bounds(r,lp.lo[j],lp.hi[j])
        baseline=lp.solve()
        assert abs(baseline-release)<TOL,(label,baseline,release)
        for key,group in subsets.items():rows[key][label]=lp.optimize(group)
        print(label,"baseline", baseline, "all",rows["all"][label],flush=True)
        for r in GROUPS:
            value=lp.optimize([r])
            singles[r][label]=value
        if label in CHECK:
            assert baseline==0,(label,baseline)
            triggered=[r for r in GROUPS if singles[r][label]>TOL]
            for r in triggered:
                lp.set_group([r])
                j=lp.indices[r]
                signs=[]
                for direction,l,h in (("forward",0,lp.hi[j]),("reverse",lp.lo[j],0)):
                    lp.bounds(r,l,h)
                    if lp.solve()>TOL:signs.append(direction)
                singles[r][label+"_direction"]="|".join(signs)
                lp.bounds(r,lp.lo[j],lp.hi[j])
            pool=[r for r in GROUPS if r not in triggered]
            safe_pool_value=lp.optimize(pool)
            print(label,"positive singles",len(triggered),"others together",safe_pool_value,flush=True)
            disjoint=[]
            while safe_pool_value>TOL:
                keep=lp.minimal_set(pool)
                assert len(keep)>=2
                opt=lp.optimize(keep)
                disjoint.append(tuple(keep))
                interactions.append(dict(assay=label,example=len(disjoint),reactions="|".join(keep),maximum=opt,
                                         singleton_positive_count=len(triggered)))
                pool=[r for r in pool if r not in keep]
                safe_pool_value=lp.optimize(pool)
            for group in [[r] for r in triggered]+list(disjoint):
                fixed,fluxes=lp.parsimonious(group)
                for rid,value in fluxes:
                    witnesses.append(dict(assay=label,addbacks="|".join(group),target_fixed=fixed,
                                          reaction=rid,flux=value))
        lp.close()
    return singles,list(rows.values()),interactions,witnesses

def ranges(net,singles):
    """FVA of each singly restored column and the same column with all 127 restored."""
    for medium in ("sealed","open","WT"):
        lp=Assay(net,medium)
        for r in GROUPS:
            lp.set_group([r])
            if medium=="WT":
                j=lp.indices["biomass_cho"]
                lp.bounds("biomass_cho",singles[r]["WT_U1_growth"]-1e-8,lp.hi[j])
            a,b=lp.flux_range(r)
            singles[r][medium+"_single_min"],singles[r][medium+"_single_max"]=a,b
            if medium=="WT":lp.bounds("biomass_cho",lp.lo[j],lp.hi[j])
        if medium!="WT":
            lp.set_group(GROUPS)
            for r in GROUPS:
                a,b=lp.flux_range(r)
                singles[r][medium+"_all_min"],singles[r][medium+"_all_max"]=a,b
        lp.close()

def main():
    net=WorkbookNetwork()
    retained=net.verify_release()
    assert not retained.intersection(GROUPS)
    subsets={"baseline":[]}
    labels={"glucloop_reactions":"glucose_list","tca_affecting_reactions":"TCA_list","atp_loop_reactions":"ATP_list"}
    for name,label in labels.items():subsets[label]=[r for r,g in GROUPS.items() if g==name]
    for x,y in [("glucose_list","TCA_list"),("glucose_list","ATP_list"),("TCA_list","ATP_list")]:
        subsets[x+"+"+y]=subsets[x]+subsets[y]
    subsets["all"]=list(GROUPS)
    singles,groups,interactions,witnesses=test_panel(net,retained,subsets)
    ranges(net,singles)
    for r in singles:
        for k in CHECK:singles[r].setdefault(k+"_direction","")
    cols=["reaction","list",*ASSAYS,*[k+"_direction" for k in CHECK],
          *[k for k in singles[next(iter(GROUPS))] if k.endswith(("_min","_max"))]]
    write("addback_individual.tsv",[{k:row[k] for k in cols} for row in singles.values()])
    write("addback_groups.tsv",groups)
    if interactions:write("addback_interactions.tsv",interactions)
    write("witnesses_flux.tsv",witnesses)
    print("Workbook and JSON SHA-256",*(hashlib.sha256(p.read_bytes()).hexdigest() for p in (BOOK,RELEASE)),flush=True)
if __name__=="__main__":
    main()
