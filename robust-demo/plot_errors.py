"""Plot signed error distributions for the exhaustive synthetic demo on matching axes."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

root = Path(__file__).resolve().parent
classic, labels, robust = np.loadtxt(root / "demo.pairs.tsv", usecols=(2, 16, 17), unpack=True)
# This demo has a complete pedigree. Somalier uses -1 for unspecified pairs
# and 0.49 to distinguish full siblings from parent-child pairs in the plot.
truth = np.full(labels.shape, np.nan)
for label, expected in [(-1, 0), (.49, .5), (.5, .5), (1, 1)]:
    truth[np.isclose(labels, label)] = expected
assert np.isfinite([classic, robust, truth]).all()
assert np.unique(truth, return_counts=True)[1].tolist() == [124030, 640, 80]

methods = [("Robust", robust, "#00796F"), ("Classic", classic, "#4056A1")]
# Within each relationship, use identical bin edges and y limits across methods.
panels = [
    ("Unrelated", 0, 400, 100, 20, 5),
    ("First-degree", .5, 400, 100, 25, 5),
    ("Same donor", 1, 200, 50, 40, 10),
]
ink, muted = "#182C42", "#465C71"
plt.rcParams.update({"font.size": 10, "text.color": ink, "xtick.color": muted,
                     "ytick.color": muted})

def plot(columns, name):
    fig, axes = plt.subplots(3, len(columns), figsize=(6.45 * len(columns), 8.55), squeeze=False)
    for col, (method, scores, color) in enumerate(columns):
        left = (col + .115) / len(columns)
        width = .813 / len(columns)
        fig.text(left, .949, f"{method} relatedness", fontsize=19, weight="bold", color=color)
        fig.text(left, .912, "Share of pairs in each 0.02-wide signed error bin", color=muted, fontsize=11)
        for row, (group, expected, stop, step, top, tick) in enumerate(panels):
            ax = axes[row, col]
            ax.set_position([left, .657 - .284 * row, width, .177])
            # Integer thousandths keep rounded TSV scores on the correct bin edge.
            error = np.rint(1000 * (scores[truth == expected] - expected)).astype(int)
            # Zoom the unrelated row but keep the full group as the denominator.
            limit = stop if expected == 0 else stop + 10
            counts, edges = np.histogram(error, bins=np.arange(-limit, limit + 1, 20))
            below, above = (error < -limit).sum(), (error > limit).sum()
            assert counts.sum() + below + above == error.size
            if below or above:
                ax.text(.97, .86, f"{below:,} below −{limit/1000:.2f}\n{above:,} above +{limit/1000:.2f}",
                        transform=ax.transAxes, ha="right", va="top", color=muted,
                        linespacing=1.5, bbox=dict(facecolor="white", edgecolor="none", pad=3))
            pct = counts * 100 / error.size
            assert pct.max() < top
            bias = error.mean() / 1000
            print(method, group, error.size, bias)
            ax.bar((edges[:-1] + 10)/1000, pct, width=.0185, color=color, zorder=2)
            ax.axvline(0, color="#8294A4", lw=1, zorder=2.5)
            ax.axvline(bias, ls=(0, (3, 2)), color=ink, lw=1.5, zorder=3)
            ax.set(xlim=(-limit/1000, limit/1000), ylim=(0, top))
            pos = np.arange(-stop, stop + 1, step)/1000
            ax.set_xticks(pos, [f"{x:.2f}".replace("-", "−") if x else "0" for x in pos])
            ax.set_yticks(np.arange(0, top+1, tick))
            ax.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
            ax.tick_params(length=0, pad=5)
            ax.grid(axis="y", color="#DDE4EB", lw=.8)
            ax.spines[:].set_visible(False)
            ax.spines["bottom"].set_visible(True)
            ax.spines["bottom"].set_color("#A2B1BF")
            ax.text(0, 1.12, group, transform=ax.transAxes, weight="bold", fontsize=12)
            ax.text(.30, 1.12, f"Expected {expected:.1f}  ·  {error.size:,} pairs",
                    transform=ax.transAxes, color=muted)
            ax.plot([.726, .772], [1.15, 1.15], color=ink, ls=(0, (3, 2)), lw=1.5,
                    transform=ax.transAxes, clip_on=False)
            ax.text(1.01, 1.12, f"Mean {bias:+.3f}".replace("-", "−"), transform=ax.transAxes, ha="right", weight="bold")
        fig.text(left + width/2, .025, "Signed error  (observed − expected)", ha="center", fontsize=11)
    fig.savefig(root / f"{name}.png", dpi=200)
    plt.close(fig)

plot(methods, "error-comparison")
