"""Cross-check selected maxima with a fresh HiGHS LP, independent of the Gurobi solves."""
import csv
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,hstack
from addback_tests import ASSAYS, GROUPS, HERE, SYNTHETIC, TOL, WorkbookNetwork, medium_bounds, write

def rows(name):
    with (HERE/name).open() as f:return list(csv.DictReader(f, delimiter="\t"))

def verify_scenario(net,assay,restored):
    medium, target=ASSAYS[assay]
    lo,hi=medium_bounds(net,medium)
    for rid in set(GROUPS)-set(restored): lo[net.ri[rid]]=hi[net.ri[rid]]=0.
    mat=net.S
    if target in SYNTHETIC:
        col=coo_matrix(([-1.],([net.mi[SYNTHETIC[target]]],[0])),shape=(len(net.mid),1))
        mat=hstack((mat,col),format="csc")
        lo=np.r_[lo,0.];hi=np.r_[hi,1000.];idx=len(lo)-1
    else:
        idx=net.ri[target]
    c=np.zeros(len(lo)); c[idx]=-1.
    res=linprog(c,A_eq=mat,b_eq=np.zeros(len(net.mid)),bounds=np.column_stack((lo,hi)),method="highs",options={
        "primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})
    assert res.success, res.message
    assert max(abs(mat@res.x))<TOL
    return max(0.,res.x[idx])

def main():
    net=WorkbookNetwork()
    grouped=rows("addback_groups.tsv")
    indiv=rows("addback_individual.tsv")
    ints=rows("addback_interactions.tsv")
    tests={}
    for a in ASSAYS:
        for r in (grouped[0],grouped[-1]):
            g=r["reaction_ids"]
            tests[a,g]=(r["scenario"],float(r[a]))
        for row in [r for r in indiv if float(r[a])>0 and a not in ("WT_U1_growth","inorganic_peroxide")][:2]:
            tests[a,row["reaction"]]=("singleton",float(row[a]))
        for r in [r for r in ints if r["assay"]==a][:2]:
            tests[a,r["reactions"]]=("joint",float(r["maximum"]))
    records=[]
    for (a,group),(label,native) in tests.items():
        new=verify_scenario(net,a,group.split("|") if group else [])
        assert abs(native-new)<1e-6,(a,group,native,new)
        records.append(dict(assay=a,label=label,reactions=group,Gurobi=native,
                            HiGHS=0. if new<TOL else float(format(new,'.10g'))))
    write("addback_independent_checks.tsv",records)
    print("Independent HiGHS maxima matched",len(records),"fresh linear programs.",flush=True)
if __name__=="__main__":main()
