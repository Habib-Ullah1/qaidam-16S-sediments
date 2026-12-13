#!/usr/bin/env python3
"""Figure 4: relative abundance of the 15 most abundant phyla and classes in the 13 sediments.

Inputs  data/qiime2/feature-table_sediments.tsv (DADA2 ASV counts, not rarefied),
        data/qiime2/taxonomy_GTDB.tsv (QIIME2 classify-sklearn, GTDB classifier)
Outputs figures/main/Figure4.{pdf,png,tiff}, results/season_means_phylum_class.tsv
Drawn at 180 mm wide (Frontiers double column), 300 dpi.
Run:  python scripts/04_taxonomy_Figure4.py  (from any folder)
"""
import csv, os, numpy as np, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
Q    = os.path.join(REPO, "data", "qiime2")
RES  = os.path.join(REPO, "results")
OUT  = os.path.join(REPO, "figures", "main")
import logging; logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)  # silence missing-font notes
mpl.rcParams.update({"font.family": ["Arial", "Liberation Sans", "DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.9})
INK, MUTED, GRID = "#1C2429", "#5C6A73", "#E3E9ED"

SED_S = ["C2", "C3", "C5", "C6", "C7", "C9", "C10"]
WATER = ["C1", "C4"]
ROCK  = ["C8", "C11"]
SED_W = ["H1", "H2", "H3", "H4", "H5", "H6"]
ORDER = SED_S + SED_W
TYPE  = {**{s: "Sediment" for s in SED_S + SED_W},
         **{s: "Water" for s in WATER}, **{s: "Rock" for s in ROCK}}
TYPE_C = {"Sediment": "#6E7E87", "Water": "#3E86B5", "Rock": "#A98B5D"}
SEASON_C = {"Summer": "#C8761F", "Winter": "#1F5A80"}

tax = {}
with open(os.path.join(Q, "taxonomy_GTDB.tsv")) as f:
    r = csv.reader(f, delimiter="\t"); next(r)
    for row in r:
        parts = row[1].split(";")
        g = {p[:3]: p[3:].strip() for p in parts if len(p) > 3}
        tax[row[0]] = (g.get("p__", "") or "Unassigned", g.get("c__", "") or "Unassigned")

with open(os.path.join(Q, "feature-table_sediments.tsv")) as f:
    lines = [l for l in f if not l.startswith("# Const")]
hdr = lines[0].lstrip("#").strip().split("\t")
samples = hdr[1:]
counts = {}
for l in lines[1:]:
    p = l.rstrip("\n").split("\t")
    counts[p[0]] = np.array([float(x) for x in p[1:]])
_keep = [samples.index(x) for x in ORDER]
counts = {k: v[_keep] for k, v in counts.items()}
samples = list(ORDER)

def table(rank):
    agg = {}
    for asv, v in counts.items():
        k = tax.get(asv, ("Unassigned", "Unassigned"))[rank]
        agg[k] = agg.get(k, 0) + v
    tot = sum(agg.values())
    rel = {k: 100 * v / tot for k, v in agg.items()}
    named = {k: v for k, v in rel.items() if k != "Unassigned"}
    top = sorted(named, key=lambda k: named[k].mean(), reverse=True)[:15]
    out = {k: rel[k] for k in top}
    other = sum(v for k, v in named.items() if k not in top)
    out["Other"] = other
    if "Unassigned" in rel: out["Unassigned"] = rel["Unassigned"]
    return out, top

PAL = ["#2E5E8E", "#C8761F", "#3E8E7E", "#A8324A", "#7B5AA6", "#8C6239", "#C2639A",
       "#4F8F3A", "#D9A441", "#2E8FA6", "#9E4B2C", "#5B6EC2", "#6E8F2E", "#B5443F",
       "#7A7F86"]
GREY_OTHER, GREY_UNASSIGNED = "#C9D1D6", "#E8ECEF"

fig = plt.figure(figsize=(180 / 25.4, 7.0))
gs = fig.add_gridspec(2, 1, left=0.085, right=0.740, top=0.950, bottom=0.112, hspace=0.30)
x = np.arange(len(ORDER))
idx = [samples.index(s) for s in ORDER]
gap = [0]*7 + [1.0]*6
xpos = x + np.array(gap)

for pi, (rank, letter, rlab) in enumerate(((0, "A", "Phylum"), (1, "B", "Class"))):
    ax = fig.add_subplot(gs[pi, 0])
    data, top = table(rank)
    keys = top + (["Other"] if "Other" in data else []) + (["Unassigned"] if "Unassigned" in data else [])
    cols = PAL[:len(top)] + [GREY_OTHER, GREY_UNASSIGNED][:len(keys) - len(top)]
    bottom = np.zeros(len(ORDER))
    for k, c in zip(keys, cols):
        v = np.array([data[k][i] for i in idx])
        ax.bar(xpos, v, bottom=bottom, width=0.82, color=c, edgecolor="white", lw=0.4, zorder=3)
        bottom += v
    ax.set_ylim(0, 100); ax.set_xlim(xpos[0] - 0.75, xpos[-1] + 0.75)
    ax.set_ylabel("Relative abundance (%)", fontsize=10, color=INK)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.tick_params(axis="y", labelsize=9.4, colors=MUTED)
    ax.set_xticks(xpos)
    ax.set_xticklabels(ORDER, fontsize=8.8, color=INK)
    ax.tick_params(axis="x", length=0, pad=4)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color("#AEB8BF")
    ax.text(-0.100, 1.085, letter, transform=ax.transAxes, ha="left", va="top",
            fontsize=13.5, fontweight="bold", color=INK)
    # season spans
    for lab, lo, hi in (("Summer", xpos[0], xpos[6]), ("Winter", xpos[7], xpos[-1])):
        ax.plot([lo - 0.41, hi + 0.41], [-10.5, -10.5], color=SEASON_C[lab], lw=2.4,
                clip_on=False, solid_capstyle="butt", zorder=4)
        ax.text((lo + hi) / 2, -12.5, lab, ha="center", va="top", fontsize=9.6,
                color=SEASON_C[lab], fontweight="bold", clip_on=False)
    # legend for this panel, to the right
    handles = [Patch(facecolor=c, edgecolor="white", label=k) for k, c in zip(keys, cols)]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.012, 1.03),
              frameon=False, fontsize=8.1, handlelength=1.0, handleheight=0.95,
              labelspacing=0.30, title=rlab, title_fontsize=9.0, alignment="left")

# season means for the Results text
os.makedirs(RES, exist_ok=True)
with open(os.path.join(RES, "season_means_phylum_class.tsv"), "w") as fo:
    fo.write("Rank\tTaxon\tSummer_mean_pct\tSummer_range\tWinter_mean_pct\tWinter_range\n")
    for rank, rl in ((0, "Phylum"), (1, "Class")):
        d, _ = table(rank)
        for k, v in sorted(d.items(), key=lambda kv: -kv[1].mean()):
            S, W = v[:7], v[7:]
            fo.write(f"{rl}\t{k}\t{S.mean():.1f}\t{S.min():.1f}-{S.max():.1f}\t{W.mean():.1f}\t{W.min():.1f}-{W.max():.1f}\n")
os.makedirs(OUT, exist_ok=True)
from PIL import Image
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, f"Figure4.{ext}"), dpi=300, facecolor="white")
Image.open(os.path.join(OUT, "Figure4.png")).convert("RGB").save(
    os.path.join(OUT, "Figure4.tiff"), compression="tiff_lzw", dpi=(300, 300))
print("saved ->", OUT)
