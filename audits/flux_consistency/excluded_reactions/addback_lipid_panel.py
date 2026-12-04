"""Screen both entire fatty-acid families with each of the 127 individual add-backs."""
import gurobipy as gp
from addback_tests import GROUPS, HERE, TOL, Assay, WorkbookNetwork, write

FAMILIES={"n3":("lnlnca","strdnc","tmndnc","clpnd","crvnc","tetpent3","tethex3"),
          "n6":("lnlc","lnlncg","dlnlcg","arachd","adrn","dcsptn1","tettet6","tetpent6")}

def main():
    net=WorkbookNetwork()
    summaries=[]
    results=[]
    for tested, products in FAMILIES.items():
        feeds=FAMILIES["n6" if tested=="n3" else "n3"]
        lp=Assay(net,"linoleate")
        lp.bounds("EX_lnlc_e",0,1000)
        all_cons=lp.model.getConstrs()
        demands=[]
        for p in products:
            col=gp.Column([-1.],[all_cons[net.mi[p+"_c"]]])
            demands.append(lp.model.addVar(lb=0,ub=1000,column=col))
        lp.model.setObjective(gp.quicksum(demands),gp.GRB.MAXIMIZE)
        for feed in (None,*feeds):
            if feed:
                lp.bounds("EX_"+feed+"_e",-1,1000)
            assert lp.optimize([])==0.,(tested,feed)
            all_addbacks_max=lp.optimize(GROUPS)
            positive=[]
            candidates=[list(GROUPS)]
            while candidates:
                pool=candidates.pop()
                maximum=lp.optimize(pool)
                if maximum<=TOL:continue
                if len(pool)==1:
                    positive.append(pool[0])
                    results.append(dict(reaction=pool[0],precursor=feed or "glucose_only",
                                        output_family=tested,pooled_maximum=maximum))
                else:
                    half=len(pool)//2
                    candidates.extend([pool[:half],pool[half:]])
            summaries.append(dict(precursor=feed or "glucose_only",output_family=tested,
                                  products="|".join(products),all_restored_maximum=all_addbacks_max,
                                  tested_singletons=len(GROUPS),
                                  positive_singletons=len(positive),positive_ids="|".join(sorted(positive))))
            if feed:lp.bounds("EX_"+feed+"_e",0,1000)
        lp.close()
    write("addback_lipid_panel.tsv",summaries)
    if results:write("addback_lipid_positive.tsv",results)
    print("Full omega panel",[(r["precursor"],r["output_family"],r["positive_singletons"]) for r in summaries],flush=True)
if __name__=="__main__":main()
