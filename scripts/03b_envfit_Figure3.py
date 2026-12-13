#!/usr/bin/env python3
"""Figure 3: PCoA of the 13 sediment communities; environmental vector fitting (envfit) table.

Inputs  data/distance_matrices/dm_*.tsv, data/metadata/sample_metadata.tsv,
        results/permanova_results.tsv (from 03a_permanova_permdisp.R)
Outputs figures/main/Figure3.{pdf,tiff,png} (ordinations A-C), results/envfit_results.tsv
        (Supplementary Table S4; no variable is significant after BH, so envfit is not drawn)

PCoA is computed on the 13 sediment samples only. envfit is a vegan-style fit of each
variable on the first two PCoA axes (9,999 seeded permutations), with
Benjamini-Hochberg correction within each distance metric. Seven variables are
tested: pH, moisture, Cl-, Na+, K+, Mg2+ and Ca2+ (pore-water ions in mg/L).
NO3- is excluded (summer values constant at ~2.0 g/L, a suspected analytical
artefact) and the H1 Na+ value is excluded (charge imbalance); see the README.
Drawn at 180 mm wide (Frontiers double column); export at 300 dpi.
Run:  python scripts/03b_envfit_Figure3.py  (from any folder)
"""
import os, numpy as np, csv, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
DATA = os.path.join(REPO, "data")
RES  = os.path.join(REPO, "results")
OUT  = os.path.join(REPO, "figures", "main")
import logging; logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)  # silence missing-font notes
mpl.rcParams.update({"font.family": ["Arial", "Liberation Sans", "DejaVu Sans"],  
                     "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.9})
INK, MUTED, GRID = "#1C2429", "#5C6A73", "#E8ECEF"
SUM_C, WIN_C, SIG, NSIG = "#C8761F", "#1F5A80", "#B5443F", "#9AA6AE"

SED_S = ["C2", "C3", "C5", "C6", "C7", "C9", "C10"]
SED_W = ["H1", "H2", "H3", "H4", "H5", "H6"]
SEDS  = SED_S + SED_W

# Environmental table: corrected sediment metadata (see docstring).
_cols = ["pH","Moisture_pct","Cl_mgL","Na_mgL","K_mgL","Mg_mgL","Ca_mgL"]  # probe EC/TN/TP/TK excluded (derived/saturated); NO3 excluded (summer values constant ~2.0 g/L, suspected IC artefact)
ENV = {}
with open(os.path.join(DATA, "metadata", "sample_metadata.tsv")) as _f:
    for _r in csv.DictReader(_f, delimiter="\t"):
        ENV[_r["SampleID"]] = tuple(float("nan") if _r[c] == "NA" else float(_r[c]) for c in _cols)
VARS = ["pH","Moisture","Cl⁻","Na⁺","K⁺","Mg²⁺","Ca²⁺"]

def read_pcoa(path):
    """Classical PCoA (as QIIME2/skbio) on the 13-sediment distance matrix."""
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    names = rows[0][-13:] if len(rows[0]) > 13 else rows[0]
    D = np.array([[float(x) for x in r[1:]] for r in rows[1:]]); labs = [r[0] for r in rows[1:]]
    n = len(D); J = np.eye(n) - 1.0 / n; B = -0.5 * J @ (D ** 2) @ J
    w, V = np.linalg.eigh(B); o = np.argsort(w)[::-1]; w, V = w[o], V[:, o]
    pos = w[w > 0]; X = V[:, :2] * np.sqrt(w[:2])
    coords = {labs[i]: (X[i, 0], X[i, 1]) for i in range(n)}
    return coords, (100 * w[0] / pos.sum(), 100 * w[1] / pos.sum())

def envfit(xy, z, nperm=9999, seed=1):
    """vegan-style envfit on a 2-D ordination: R2 of the regression of z on the
    two axes, with a permutation test on the sample labels."""
    ok = ~np.isnan(z); xy, z = xy[ok], z[ok]
    X = np.column_stack([np.ones(len(xy)), xy])
    def r2(zz):
        beta, *_ = np.linalg.lstsq(X, zz, rcond=None)
        fit = X @ beta
        ss = ((zz - zz.mean()) ** 2).sum()
        return 0.0 if ss == 0 else 1 - ((zz - fit) ** 2).sum() / ss
    obs = r2(z)
    rng = np.random.default_rng(seed)
    ge = sum(1 for _ in range(nperm) if r2(rng.permutation(z)) >= obs - 1e-12)
    # direction: correlation of z with each axis, scaled to unit length
    c = np.array([np.corrcoef(xy[:, k], z)[0, 1] for k in (0, 1)])
    c = c / (np.linalg.norm(c) or 1)
    return obs, (ge + 1) / (nperm + 1), c

def bh(ps):
    n = len(ps); order = np.argsort(ps); adj = np.empty(n); prev = 1.0
    for rank, i in enumerate(reversed(order)):
        prev = min(prev, ps[i] * n / (n - rank)); adj[i] = prev
    return adj


# Layout: one row of three ordinations (A-C). envfit results are written to a table only.
import csv
PERM = {}
with open(os.path.join(RES, "permanova_results.tsv")) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        PERM[row["Metric"]] = row

METRICS = [("Bray-Curtis", "dm_Bray-Curtis.tsv"),
           ("Weighted UniFrac", "dm_Weighted_UniFrac.tsv"),
           ("Jaccard", "dm_Jaccard.tsv")]
GROUPS = [("Physical", ["pH", "Moisture"]),
          ("Porewater ions", VARS[2:])]
VORDER = [v for _, g in GROUPS for v in g]
POS = {v: i for i, v in enumerate(reversed(VORDER))}

fig = plt.figure(figsize=(180 / 25.4, 3.55))
gs = fig.add_gridspec(1, 3, left=0.085, right=0.988, top=0.80, bottom=0.25, wspace=0.34)

results = {}
for col, (name, rel) in enumerate(METRICS):
    coords, prop = read_pcoa(os.path.join(DATA, "distance_matrices", rel))
    xy = np.array([coords[s] for s in SEDS])
    fits = [envfit(xy, np.array([ENV[s][i] for s in SEDS]), seed=100 + i) for i in range(len(VARS))]
    padj = bh(np.array([f[1] for f in fits]))
    results[name] = list(zip(VARS, [f[0] for f in fits], [f[1] for f in fits], padj))

    ax = fig.add_subplot(gs[0, col])
    for grp, c, mk, ms in ((SED_S, SUM_C, "o", 104), (SED_W, WIN_C, "^", 118)):
        pts = np.array([coords[k] for k in grp])
        m, C = pts.mean(0), np.cov(pts.T)
        w, V = np.linalg.eigh(C); t = np.linspace(0, 2 * np.pi, 200)
        e = (V * np.sqrt(np.maximum(w, 0))) @ np.array([np.cos(t), np.sin(t)]) + m[:, None]
        ax.fill(e[0], e[1], color=c, alpha=0.10, zorder=1, lw=0)
        ax.plot(e[0], e[1], ls=(0, (5, 4)), color=c, lw=1.0, alpha=0.75, zorder=2)
        # filled marks with a white keyline: open marks of this size read as outlines
        # rather than as data, and lose against the ellipse fill
        ax.scatter(pts[:, 0], pts[:, 1], s=ms, marker=mk, facecolor=c,
                   edgecolor="white", linewidth=1.1, zorder=4)
    # aspect is left free: these ordinations have a PCo2 range three times smaller
    # than PCo1, so an equal-aspect box would compress each panel to an unreadable
    # band. The per-axis variance explained is printed on the axis labels instead.
    r = PERM[name]
    ax.set_xlabel(f"PCo1 ({prop[0]:.1f}%)", fontsize=9.8, color=INK, labelpad=2)
    ax.set_ylabel(f"PCo2 ({prop[1]:.1f}%)", fontsize=9.8, color=INK, labelpad=2)
    ax.tick_params(labelsize=8.8, colors=MUTED)
    ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True); ax.margins(0.20)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color("#AEB8BF")
    ax.text(0.0, 1.21, f"{'ABC'[col]}  {name}", transform=ax.transAxes, ha="left",
            va="bottom", fontsize=10.2, fontweight="bold", color=INK)
    sx, sha = (1.0, "right") if col == 2 else (0.0, "left")
    ax.text(sx, 1.04, f"PERMANOVA R² = {float(r['R2']):.3f}\n"
                      f"p = {float(r['p']):.4g}; PERMDISP p = {float(r['PERMDISP_p']):.2f}",
            transform=ax.transAxes, ha=sha, va="bottom", fontsize=8.2,
            color=MUTED, linespacing=1.4)

fig.legend(handles=[Line2D([], [], marker="o", ls="", mfc=SUM_C, mec="white", mew=1.1, ms=8.0,
                           label="Summer  (n = 7)"),
                    Line2D([], [], marker="^", ls="", mfc=WIN_C, mec="white", mew=1.1, ms=8.5,
                           label="Winter  (n = 6)")],
           loc="lower center", bbox_to_anchor=(0.5, 0.004), frameon=False, fontsize=8.7,
           ncol=2, handletextpad=0.6, columnspacing=2.0, handlelength=1.5, labelspacing=0.5)

os.makedirs(OUT, exist_ok=True); os.makedirs(RES, exist_ok=True)
from PIL import Image
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, f"Figure3.{ext}"), dpi=300, facecolor="white")
# Frontiers: RGB TIFF, 300 dpi, 180 mm wide
Image.open(os.path.join(OUT, "Figure3.png")).convert("RGB").save(
    os.path.join(OUT, "Figure3.tiff"), compression="tiff_lzw", dpi=(300, 300))
print("saved ->", OUT)
with open(os.path.join(RES, "envfit_results.tsv"), "w") as fo:
    fo.write("Metric\tVariable\tR2\tp\tp_BH\n")
    for name, res in results.items():
        for v, r2v, p, q in res: fo.write(f"{name}\t{v}\t{r2v:.3f}\t{p:.4f}\t{q:.4f}\n")
