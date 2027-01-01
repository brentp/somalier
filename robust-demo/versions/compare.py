"""Plot v0.3.7 classic vs v0.4.0 robust relatedness on the 500-site demo."""
from pathlib import Path
import csv
from itertools import zip_longest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from matplotlib.lines import Line2D
import numpy as np

root = Path(__file__).resolve().parent
with (root.parent / "conditions.tsv").open() as f:
    conditions = {r["sample"]:r["condition"] for r in csv.DictReader(f, delimiter="\t")}
assert len(conditions) == 500
data = []
seen = set()
with (root / "v0.3.7.pairs.tsv").open() as f, (root / "v0.4.0.pairs.tsv").open() as g:
    for a, b in zip_longest(csv.DictReader(f, delimiter="\t"), csv.DictReader(g, delimiter="\t")):
        assert a and b and all(v == b[k] for k, v in a.items())
        x,y = sorted((a['#sample_a'], a['sample_b']))
        assert x != y and (x,y) not in seen
        seen.add((x,y))
        # -1 = unspecified (unrelated here), 0.49 = full siblings.
        t = {-1:0, .49:.5, .5:.5, 1:1}[round(float(a["expected_relatedness"]), 2)]
        typ = "/".join(sorted([conditions[x],conditions[y]]))
        data.append((t, float(a["relatedness"]),float(b["robust_relatedness"]),typ,x[0]==y[0]))
assert len(seen)==124750
truth,old,new,types,same = map(np.asarray,zip(*data))
scores = np.stack((old,new))
assert np.isfinite(scores).all()
errors = scores - truth
names = ["Unrelated","First-degree","Same donor"]
groups = [0,.5,1]
selections = [
    (0,"Clean, same population","clean/clean",True),
    (0,"Clean, different populations","clean/clean",False),
    (0,"Autozygosity","clean/inbred",True),
    (0,"Allelic dropout","clean/dropout",True),
    (0,"Contamination","clean/mixed",True),
    (.5,"Clean","clean/clean",True),
    (.5,"Allelic dropout","clean/dropout",True),
    (.5,"Tumor","clean/tumor",True),
    (1,"Clean repeat","clean/repeat",True),
    (1,"Allelic dropout","clean/dropout",True),
    (1,"Tumor–normal","clean/tumor",True),
]
with (root/"cohort-summary.tsv").open("w") as f:
    out=csv.writer(f,delimiter="\t",lineterminator="\n")
    out.writerow(["expected","conditions","populations","pairs","metric","mean","mean_error","sd","mean_absolute_error","gt_0.2","lt_0.4"])
    for t in groups:
        masks=[("all","all",truth==t)]
        for typ in sorted(set(types[truth==t])):
            for flag in (True,False):
                m=(types==typ)&(same==flag)&(truth==t)
                if m.any(): masks.append((typ,"same" if flag else "different",m))
        for typ,pop,m in masks:
            for metric,x in zip(("v0.3.7 relatedness","v0.4.0 robust_relatedness"),scores[:,m]):
                out.writerow([t,typ,pop,len(x),metric,*[f"{v:.6f}" for v in (x.mean(),(x-t).mean(),x.std(),np.abs(x-t).mean())],sum(x>.2),sum(x<.4)])

ink,sub,grid = "#142C41","#465E70","#DCE5EA"
colors = ["#4856A4","#00836F"]
plt.rcParams.update({"text.color":ink,"xtick.color":sub,"ytick.color":sub,"font.size":11})
fig=plt.figure(figsize=(14,10),facecolor="white")
def label(x,y,s,size=11,c=ink,weight="normal",align="left"):
    fig.text(x,y,s,fontsize=size,color=c,fontweight=weight,ha=align,va="center")
def signed(x):
    return f"{x:+.3f}".replace("-","−") if abs(x)>=.0005 else "0.000"
def rule(y):
    fig.add_artist(Line2D([.045,.965],[y,y],lw=.9,color=grid,transform=fig.transFigure))
label(.045,.955,"Relatedness error across 124,750 pairs",23,ink,"bold")
label(.045,.913,"500 simulated samples   ·   500 autosomal sites   ·   Error = observed − expected",12,sub)
for x,c,s in zip([.652,.652],colors,["v0.3.7   Classic relatedness","v0.4.0   Robust relatedness"]):
    y=.953 if c==colors[0] else .916
    label(x,y,"●",16,c)
    label(x+.021,y,s,13,c,"bold")
rule(.88)
for j,(name,t,limit,top,interval) in enumerate(zip(names,groups,[400,410,210],[20,25,40],[5,5,10])):
    l=.062+j*.315
    m=truth==t
    label(l,.848,name,15,ink,"bold")
    label(l,.817,f"Expected {t:.1f}   ·   {m.sum():,} pairs",11,sub)
    ax=fig.add_axes([l,.624,.265,.16])
    edges=np.arange(-limit,limit+1,20)
    for e,c in zip(errors[:,m],colors):
        counts,_=np.histogram(np.rint(e*1000).astype(int),edges)
        pct=counts*100/e.size
        assert pct.max()<=top
        ax.stairs(pct,edges/1000,fill=True,color=c,alpha=.18,lw=0)
        ax.stairs(pct,edges/1000,color=c,lw=1.95)
    ax.axvline(0,color=ink,lw=1,ls=(0,(3,3)))
    ax.set(xlim=(-limit/1000,limit/1000),ylim=(0,top))
    step=.1 if t==1 else .2
    ax.set_xticks(np.arange(-2,3)*step, [f"{i*step:.1f}".replace("-","−") if i else "0" for i in range(-2,3)])
    ax.set_yticks(np.arange(0,top+1,interval))
    ax.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    ax.tick_params(length=0,pad=5,labelsize=10)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y",lw=.7,color=grid)
    if j==0:
        outside=(np.abs(errors[0,m])>.40001).sum()
        assert not (np.abs(errors[1,m])>.40001).any()
label(.045,.568,f"Bars show the share of each group per 0.02 of error. The unrelated panel excludes {outside:,} classic scores outside ±0.40 from view only.",10.5,sub)
rule(.545)
label(.045,.51,"Mean signed error by sample condition",16,ink,"bold")
label(.045,.473,"Relationship",10,sub,"bold")
label(.175,.473,"Condition",10,sub,"bold")
label(.425,.473,"Pairs",10,sub,"bold","right")
label(.875,.473,"Classic",11,colors[0],"bold","right")
label(.96,.473,"Robust",11,colors[1],"bold","right")
x0,x1=.46,.798
def xpos(v):return x0+(v+.25)/.5*(x1-x0)
for z in [-.2,-.1,0,.1,.2]:
    xx=xpos(z)
    label(xx,.473,f"{z:+.1f}".replace("-","−") if z else "0",10,sub,"normal","center")
    fig.add_artist(Line2D([xx,xx],[.084,.456],color=grid if z else "#8798A7",lw=.9,transform=fig.transFigure))
for i,(t,name,typ,flag) in enumerate(selections):
    m=(truth==t)&(types==typ)&(same==flag)
    y=.437-i*.032-(i>=5)*.012-(i>=8)*.012
    if i in [5,8]:rule(y+.022)
    if i in [0,5,8]:label(.045,y,names[groups.index(t)],11,ink,"bold")
    label(.175,y,name,11)
    label(.425,y,f"{m.sum():,}",10.5,sub,align="right")
    values=errors[:,m].mean(axis=1)
    assert np.max(np.abs(values))<.25
    fig.add_artist(Line2D([xpos(z) for z in values],[y,y],color="#A8B8C4",lw=2.1,transform=fig.transFigure))
    for val,c,right in zip(values,colors,[.875,.96]):
        fig.add_artist(Line2D([xpos(val)],[y],color=c,marker="o",markersize=8.2,mec="white",mew=.85,transform=fig.transFigure))
        label(right,y,signed(val),11,c,"bold","right")
rule(.072)
label(.045,.048,"Selected comparisons pair one clean sample with the indicated condition. Both samples come from the same population unless marked otherwise.",10,sub)
label(.045,.025,"Dashed and solid reference lines mark zero error. Negative values indicate underestimation and positive values indicate overestimation.",10,sub)
fig.savefig(root/"cohort-comparison.png",dpi=185)
