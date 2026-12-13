#!/usr/bin/env python3
"""Figure 2: alpha diversity of summer (n = 7) and winter (n = 6) sediment communities.

Kruskal-Wallis test (tie-corrected) in each panel. Metrics were computed in QIIME2
(core-metrics-phylogenetic, rarefied to 63,236 reads per sample).
  A  Shannon entropy                 p = 0.032
  B  Observed ASVs                   p = 0.668
  C  Faith's phylogenetic diversity  p = 0.775
  D  Pielou's evenness               p = 0.022
Input   data/derived/alpha_diversity.tsv
Outputs figures/main/Figure2.{pdf,png,tiff}  (180 mm wide, 300 dpi)
Run:  python scripts/02_alpha_diversity_Figure2.py  (from any folder)
"""
import pandas as pd, numpy as np, matplotlib as mpl, os, math
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
SRC  = os.path.join(REPO, "data", "derived", "alpha_diversity.tsv")
OUT  = os.path.join(REPO, "figures", "main")
import logging; logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)  # silence missing-font notes
mpl.rcParams.update({"font.family": ["Arial", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.9})

INK, MUTED, GRID = "#1C2429", "#5C6A73", "#E3E9ED"
SUM_C, WIN_C = "#C8761F", "#1F5A80"          # matches Figure 4-3: summer orange, winter blue
SUM_F, WIN_F = "#F6E6D4", "#DCE8F0"
SIG = "#B5443F"

def kruskal(a, b):
    """Kruskal-Wallis H with tie correction; two-sided p from chi-square, df = 1."""
    allv = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    n = len(allv)
    ranks = np.empty(n)
    i = 0
    ties = []
    while i < n:
        j = i
        while j + 1 < n and allv[j + 1][0] == allv[i][0]:
            j += 1
        ranks[i:j + 1] = (i + j) / 2 + 1
        if j > i:
            ties.append(j - i + 1)
        i = j + 1
    g = np.array([t for _, t in allv])
    R = [ranks[g == k].sum() for k in (0, 1)]
    nk = [int((g == k).sum()) for k in (0, 1)]
    H = 12.0 / (n * (n + 1)) * sum(R[k] ** 2 / nk[k] for k in (0, 1)) - 3 * (n + 1)
    if ties:
        H /= 1 - sum(t ** 3 - t for t in ties) / (n ** 3 - n)
    return H, math.erfc(math.sqrt(H / 2))

t = pd.read_csv(SRC, sep="\t")
t = t[t["Type"] == "Sediment"]
PANELS = [("shannon_entropy",  "Shannon entropy (H′)",      "A"),
          ("observed_features", "Observed ASVs",               "B"),
          ("faith_pd",          "Faith's phylogenetic diversity", "C"),
          ("pielou_evenness",   "Pielou's evenness",           "D")]

fig, axes = plt.subplots(2, 2, figsize=(180 / 25.4, 4.9))
fig.subplots_adjust(left=0.108, right=0.975, top=0.945, bottom=0.115,
                    wspace=0.30, hspace=0.26)
rng = np.random.default_rng(7)

for ax, (metric, label, letter) in zip(axes.ravel(), PANELS):
    sub = t[t["metric"] == metric]
    su = sub[sub["Season"] == "Summer"]
    wi = sub[sub["Season"] == "Winter"]
    H, p = kruskal(su["value"].values, wi["value"].values)
    sig = p < 0.05

    bp = ax.boxplot([su["value"].values, wi["value"].values], positions=[0, 1],
                    widths=0.52, patch_artist=True, showfliers=False, whis=1.5,
                    medianprops=dict(lw=1.8), zorder=2)
    for patch, ec, fc in zip(bp["boxes"], (SUM_C, WIN_C), (SUM_F, WIN_F)):
        patch.set(facecolor=fc, edgecolor=ec, linewidth=1.3)
    for k in ("whiskers", "caps"):
        for ln, c in zip(bp[k], (SUM_C, SUM_C, WIN_C, WIN_C)):
            ln.set(color=c, linewidth=1.2)
    for ln, c in zip(bp["medians"], (SUM_C, WIN_C)):
        ln.set(color=c)

    for x, grp, col, mk in ((0, su, SUM_C, "o"), (1, wi, WIN_C, "^")):
        jit = rng.uniform(-0.14, 0.14, len(grp))
        ax.scatter(x + jit, grp["value"].values, s=30, marker=mk, facecolor="white",
                   edgecolor=col, linewidth=1.3, zorder=4)
        if (grp["SampleID"] == "H1").any() and metric in ("shannon_entropy", "pielou_evenness"):
            k = list(grp["SampleID"]).index("H1")
            ax.annotate("H1", (x + jit[k], grp["value"].values[k]),
                        xytext=(13, -1), textcoords="offset points",
                        fontsize=8.5, color=SIG, fontweight="bold", va="center",
                        arrowprops=dict(arrowstyle="-", color=SIG, lw=0.9,
                                        shrinkA=0, shrinkB=3))

    lo, hi = ax.get_ylim()
    span = hi - lo
    ax.set_ylim(lo - 0.06 * span, hi + 0.30 * span)
    ybar = hi + 0.09 * span
    ax.plot([0, 0, 1, 1], [ybar, ybar + 0.035 * span, ybar + 0.035 * span, ybar],
            color=SIG if sig else MUTED, lw=1.1, clip_on=False, zorder=5)
    ax.text(0.5, ybar + 0.065 * span,
            ("p = %.3f" % p) + ("  *" if sig else "  N.S."),
            ha="center", va="bottom", fontsize=9.6,
            color=SIG if sig else MUTED, fontweight="bold" if sig else "normal")

    ax.set_xticks([])
    ax.set_ylabel(label, fontsize=10.2, color=INK, labelpad=5)
    ax.tick_params(axis="y", labelsize=9.6, colors=MUTED)
    ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color("#AEB8BF")
    ax.set_xlim(-0.62, 1.62)
    ax.text(-0.185, 1.10, letter, transform=ax.transAxes, ha="left", va="top",
            fontsize=13.5, fontweight="bold", color=INK)

fig.legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", mec=SUM_C, mew=1.3,
                           ms=6.5, label="Summer  (n = 7)"),
                    Line2D([], [], marker="^", ls="", mfc="white", mec=WIN_C, mew=1.3,
                           ms=6.5, label="Winter  (n = 6)")],
           loc="lower center", frameon=False, fontsize=10.2, ncol=2,
           bbox_to_anchor=(0.5, 0.002), handletextpad=0.6, columnspacing=3.0)

os.makedirs(OUT, exist_ok=True)
from PIL import Image
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, f"Figure2.{ext}"), dpi=300, facecolor="white")
Image.open(os.path.join(OUT, "Figure2.png")).convert("RGB").save(
    os.path.join(OUT, "Figure2.tiff"), compression="tiff_lzw", dpi=(300, 300))
print("saved ->", OUT)
