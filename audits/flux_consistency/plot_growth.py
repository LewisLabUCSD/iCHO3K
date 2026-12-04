"""Compare observed net growth with the generic model's capacity without imputing infeasible intervals."""
import csv
from pathlib import Path

import numpy as np
from matplotlib import colormaps, colors, pyplot as plt
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent


def main():
    with (HERE/"conditions/generic_conditions.tsv").open() as f:
        data = [r for r in csv.DictReader(f,delimiter="\t") if r["scenario"]=="measured_lb"]
    batches = sorted({(r["cell_line"],r["batch"]) for r in data})
    intervals = sorted({r["interval"] for r in data},key=lambda x:int(x.split()[0][1:]))
    observed = np.full((len(batches),len(intervals)),np.nan)
    predicted = np.full_like(observed,np.nan)
    for r in data:
        cell = batches.index((r["cell_line"],r["batch"])),intervals.index(r["interval"])
        observed[cell] = float(r["observed_net_growth_h"])
        if r["status"]=="optimal":
            predicted[cell] = float(r["biomass_h"])
    assert np.isfinite(observed).all()
    scale = colors.TwoSlopeNorm(vmin=min(-0.01, np.nanmin(observed)), vcenter=0,
                                vmax=max(np.nanmax(observed),np.nanmax(predicted)))
    cmap = colormaps["RdBu"].copy()
    cmap.set_bad("#dedede")
    fig, axes = plt.subplots(1,2,figsize=(10.5,6.0),sharey=True)
    for ax, matrix, title in zip(axes,(observed,predicted),("Measured net growth","Maximum model growth")):
        im = ax.imshow(np.ma.masked_invalid(matrix),cmap=cmap,norm=scale,aspect="auto")
        ax.set_title(title,fontsize=13,pad=10)
        ax.set_xticks(range(len(intervals)),[s.replace("P","").replace(" to ","–") for s in intervals])
        ax.set_yticks(range(len(batches)),[f"{a} {b}" for a,b in batches])
        ax.set_xlabel("Culture days")
        for i in range(len(batches)):
            for j in range(len(intervals)):
                val = matrix[i,j]
                if np.isfinite(val):
                    rgba = cmap(scale(val))
                    luminance = 0.2126*rgba[0]+0.7152*rgba[1]+0.0722*rgba[2]
                    ax.text(j,i,f"{val:.3f}",ha="center",va="center",
                            fontsize=8,color="black" if luminance>0.5 else "white")
        ax.set_xticks(np.arange(-0.5,len(intervals),1),minor=True)
        ax.set_yticks(np.arange(-0.5,len(batches),1),minor=True)
        ax.grid(which="minor",color="white",linewidth=1)
        ax.tick_params(which="minor",length=0)
        ax.axhline(2.5,color="#333333",linewidth=1)
    fig.subplots_adjust(left=.11,right=.92,bottom=.21,top=.84,wspace=.08)
    bar = fig.colorbar(im,cax=fig.add_axes([.935,.21,.012,.63]))
    bar.set_label("h⁻¹")
    fig.suptitle("CHO culture growth across 48 measured intervals",fontsize=17,y=.966)
    fig.legend(handles=[Patch(facecolor="#dedede",label="Infeasible under the specified constraints")],
               loc="lower center",bbox_to_anchor=(.48,.04),frameon=False)
    fig.text(.5,.027,"Generic biomass objective. Measured exchange rates set lower bounds. ATP maintenance floor 8.5 mmol/gDW/h.",
             ha="center",fontsize=9)
    fig.savefig(HERE/"growth_comparison.png",dpi=180,bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
