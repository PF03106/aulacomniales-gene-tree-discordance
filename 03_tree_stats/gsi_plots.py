#!/usr/bin/env python3
"""Figures for gsi.py (uncollapsed gene trees, L5892 excluded).

  fig_gsi_distribution.svg   per-gene gsi of each species (violin + points), ensemble gsi (black bar)
                             and the permutation null mean (grey dashed bar); species in tree order
  fig_gsi_vs_information.svg per-gene gsi of the three PAT species against the number of
                             parsimony-informative sites of the gene (log scale), with Spearman rho
SVG with editable text, plus PNG previews.
Usage (conda activate R_env): python gsi_plots.py
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import treeutil as T  # noqa: E402

D = "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/gsi"
SPECIES = ["heterostichum", "androgynum", "palustre", "turgidum", "acuminatum"]
COLOR = {s: T.SPECIES_COLORS[f"Aulacomnium_{s}"] for s in SPECIES}
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"svg.fonttype": "none", "font.family": "DejaVu Sans", "font.size": 9,
                     "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})


def read(name):
    return list(csv.DictReader(open(os.path.join(D, name)), delimiter="\t"))


def save(fig, name):
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(D, f"{name}.{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("wrote", os.path.join(D, name + ".svg"))


def main():
    genes = [r for r in read("gsi_per_gene.tsv") if r["collapse_below"] == "0" and r["in_ensemble"] == "yes"]
    summ = {r["species"]: r for r in read("gsi_summary.tsv") if r["collapse_below"] == "0"}
    rng = np.random.default_rng(1)

    # 1. distribution
    fig, ax = plt.subplots(figsize=(6.6, 3.4))
    for i, sp in enumerate(SPECIES):
        v = np.array([float(r[f"gsi_{sp}"]) for r in genes if r[f"gsi_{sp}"] != "NA"])
        if v.std() > 0:
            parts = ax.violinplot(v, positions=[i], widths=0.8, showextrema=False)
            for p in parts["bodies"]:
                p.set_facecolor(COLOR[sp])
                p.set_alpha(0.2)
                p.set_edgecolor("none")
        ax.scatter(i + rng.uniform(-0.2, 0.2, v.size), v, s=8, color=COLOR[sp], alpha=0.7, lw=0)
        s = summ[sp]
        ax.plot([i - 0.32, i + 0.32], [float(s["ensemble_gsi"])] * 2, color=INK, lw=1.8)
        ax.plot([i - 0.32, i + 0.32], [float(s["null_mean"])] * 2, color=INK2, lw=1, ls=(0, (3, 2)))
        ax.text(i, 1.07, f"{float(s['ensemble_gsi']):.2f}", ha="center", fontsize=8, color=INK)
        ax.text(i, -0.13, f"mono {float(s['share_monophyletic']) * 100:.0f}%\nn = {s['n_genes']}",
                ha="center", va="top", fontsize=7, color=INK2)
    ax.set_xticks(range(len(SPECIES)), [f"A. {s}" for s in SPECIES], fontstyle="italic", rotation=0, fontsize=8)
    ax.tick_params(axis="x", pad=26)
    ax.set_ylim(-0.04, 1.12)
    ax.set_ylabel("gsi per gene tree")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_title("Genealogical sorting index (gsi). Black bar: ensemble gsi (value above);\n"
                 "dashed bar: permutation null mean; mono = share of gene trees with the species monophyletic",
                 loc="left", fontsize=8, color=INK)
    save(fig, "fig_gsi_distribution")

    # 2. gsi vs informativeness (PAT species)
    info = {r["gene"]: r for r in read("gene_information.tsv")}
    rho = {(r["species"], r["measure"]): r for r in read("gsi_vs_information.tsv")}
    fig, axes = plt.subplots(1, 3, figsize=(9.0, 2.9), sharey=True)
    for ax, sp in zip(axes, ["palustre", "turgidum", "acuminatum"]):
        pts = [(float(info[r["gene"]]["parsimony_informative_sites"]), float(r[f"gsi_{sp}"]))
               for r in genes if r[f"gsi_{sp}"] != "NA" and info.get(r["gene"], {}).get("parsimony_informative_sites") not in (None, "", "None")]
        x, y = np.array(pts).T
        ax.scatter(x, y, s=10, color=COLOR[sp], alpha=0.75, lw=0)
        ax.set_xscale("log")
        ax.grid(color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        r = rho[(sp, "parsimony_informative_sites")]
        ax.set_title(f"A. {sp}", loc="left", fontsize=9, fontstyle="italic", color=INK)
        ax.text(0.02, 0.04, f"Spearman ρ = {float(r['spearman_rho']):.2f}  (n = {r['n_genes']})",
                transform=ax.transAxes, fontsize=8, color=INK)
        ax.set_xticks([50, 100, 200, 500], ["50", "100", "200", "500"])
        ax.minorticks_off()
        ax.set_xlabel("Parsimony-informative sites (log)")
    axes[0].set_ylabel("gsi per gene tree")
    axes[0].set_ylim(-0.04, 1.04)
    save(fig, "fig_gsi_vs_information")


if __name__ == "__main__":
    main()
