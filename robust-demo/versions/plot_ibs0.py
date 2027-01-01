"""Plot the two release TSVs on shared axes using all pairs in the synthetic cohort."""
from pathlib import Path
import csv
from itertools import zip_longest

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

root = Path(__file__).resolve().parent
def pairs():
    seen = set()
    with (root / "v0.3.7.pairs.tsv").open() as f, (root / "v0.4.0.pairs.tsv").open() as g:
        for a,b in zip_longest(csv.DictReader(f, delimiter="\t"), csv.DictReader(g, delimiter="\t")):
            assert a and b and all(a[k] == b[k] for k in
                                   ("#sample_a","sample_b","ibs0","expected_relatedness"))
            key = a["#sample_a"], a["sample_b"]
            assert key not in seen
            seen.add(key)
            yield (int(a["ibs0"]), float(a["relatedness"]), float(b["robust_relatedness"]),
                   round(float(a["expected_relatedness"]), 2))

ibs, classic, robust, labels = np.array(list(pairs())).T
assert len(ibs) == 124750 and np.isfinite([ibs, classic, robust, labels]).all()
# The pedigree is complete in this simulation. Somalier uses 0.49 to flag siblings.
groups = [
    (-1, "Unrelated", "#356CA3", 6, .13),
    (.5, "Parent–child", "#DB681F", 14, .58),
    (.49, "Full siblings", "#008374", 14, .72),
    (1, "Same donor", "#923E95", 18, .68),
]
assert [(labels==g[0]).sum() for g in groups] == [124030,480,160,80]
ink, sub = "#142C41", "#435B71"
plt.rcParams.update({"font.size":11, "text.color":ink,"xtick.color":sub,"ytick.color":sub})
fig, axes = plt.subplots(1, 2, figsize=(14.4,7.6), sharex=True, sharey=True)
fig.subplots_adjust(left=.071, right=.975, top=.755, bottom=.147, wspace=.13)
fig.text(.055,.925,"IBS0 and relatedness across 124,750 pairs",size=22,weight="bold")
fig.text(.975,.927,"500 simulated samples   ·   500 autosomal sites",size=12,ha="right",color=sub)
handles = [Line2D([], [], linestyle="", marker="o", markersize=8, markeredgewidth=0,
                  color=c, label=f"{label}  ({(labels==v).sum():,})") for v,label,c,_,_ in groups]
fig.legend(handles=handles, loc="center", bbox_to_anchor=(.5,.863), ncol=4, fontsize=12,
           frameon=False, handletextpad=.12, columnspacing=2.4)
for ax, y, title in zip(axes,(classic,robust),("v0.3.7   ·   relatedness","v0.4.0   ·   robust_relatedness")):
    ax.set_title(title, loc="left", pad=12, fontsize=15, weight="bold")
    ax.set(xlim=(-4,112),ylim=(-1.04,1.27),xticks=np.arange(0,111,10),
           yticks=np.arange(-1,1.26,.25))
    ax.set_axisbelow(True)
    ax.grid(color="#E4EBF1", lw=.75)
    for ref in (0,.5,1):
        ax.axhline(ref,ls=(0,(4,4)), lw=1.05, color="#7B91A3",zorder=1)
    for v,_,c,size,alpha in groups:
        m=labels==v
        ax.scatter(ibs[m], y[m], color=c, s=size, alpha=alpha, edgecolors="none",zorder=2)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,labelleft=True, labelsize=10)
    ax.set_xlabel("IBS0 count",fontsize=12,labelpad=10)
axes[0].set_ylabel("Relatedness score", fontsize=12,labelpad=9)
fig.text(.055,.032,"IBS0 counts jointly called sites with opposite homozygous genotypes. Dashed lines mark expected scores of 0, 0.5 and 1.",
         fontsize=11,color=sub)
fig.savefig(root / "ibs0-comparison.png",dpi=200)
