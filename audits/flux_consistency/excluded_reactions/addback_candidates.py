"""Jointly test defined review candidates; optionally add curated reaction groups from a TSV."""
import csv
import sys
from addback_tests import ASSAYS, GROUPS, HERE, Assay, WorkbookNetwork, write

def main():
    groups={"baseline":[], "BCKDH_trio":["OIVD1m","OIVD2m","OIVD3m"],
            "BCKDH_trio_plus_2OXOADOXm":["OIVD1m","OIVD2m","OIVD3m","2OXOADOXm"],
            "ICDHxm":["ICDHxm"],"four_dehydrogenases_plus_ICDHxm":["OIVD1m","OIVD2m","OIVD3m","2OXOADOXm","ICDHxm"]}
    if len(sys.argv)>1:
        with open(sys.argv[1]) as f:
            for row in csv.DictReader(f,delimiter="\t"):
                assert row["label"] not in groups
                groups[row["label"]]=row["reaction_ids"].split("|")
    assert all(set(g)<=set(GROUPS) for g in groups.values())
    net=WorkbookNetwork()
    rows={k:dict(candidate=k,reaction_ids="|".join(rs)) for k,rs in groups.items()}
    for assay,(medium,target) in ASSAYS.items():
        lp=Assay(net,medium,target)
        for k,rs in groups.items(): rows[k][assay]=lp.optimize(rs)
        lp.close()
    write("addback_candidates.tsv",list(rows.values()))
    for k,r in rows.items():print(k,r,flush=True)

if __name__=="__main__": main()
