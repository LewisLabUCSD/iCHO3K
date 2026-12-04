"""Enumerate positive pairs among add-backs individually negative for a given artifact."""
import sys
from addback_tests import ASSAYS, GROUPS, HERE, TOL, Assay, WorkbookNetwork, write


def main():
    net=WorkbookNetwork()
    checks=sys.argv[1:] or ["sealed_ATPM","sealed_glucose","C_free_glucose_export","masked_inorganic_peroxide"]
    all_pairs=[]
    summaries=[]
    for assay in checks:
        lp=Assay(net,*ASSAYS[assay])
        negative=[r for r in GROUPS if lp.optimize([r])<=TOL]
        assert lp.optimize([])==0
        positives=[]
        solved=skipped=0
        for j,r in enumerate(negative):
            # A zero optimum for a superset proves every contained pair negative.
            pending=[negative[j+1:]] if j+1<len(negative) else []
            while pending:
                partners=pending.pop()
                val=lp.optimize([r,*partners])
                solved+=1
                if val<=TOL:
                    skipped+=len(partners)
                elif len(partners)==1:
                    positives.append(dict(assay=assay,reaction_A=r,reaction_B=partners[0],maximum=val))
                else:
                    m=len(partners)//2
                    pending.extend([partners[:m],partners[m:]])
        total=len(negative)*(len(negative)-1)//2
        assert skipped+len(positives)==total
        # Keep explicit summary when no positive pair is found.
        summary=dict(assay=assay,single_negative=len(negative),tested_pairs=total,
                     positive_pairs=len(positives),negative_pairs=skipped,group_and_pair_LPs=solved)
        print(summary,flush=True)
        summaries.append(summary)
        all_pairs.extend(positives)
        lp.close()
    write("addback_pair_summary.tsv",summaries)
    if all_pairs:write("addback_pairs.tsv",all_pairs)

if __name__=="__main__": main()
