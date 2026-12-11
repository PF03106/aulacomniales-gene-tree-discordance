#!/usr/bin/env python3
"""Figures for the divergence statistics made by divergence_stats.py.

  fig_pi.svg                 pi per species (point + 95% CI), species in tree order
  fig_tree_divergence.svg    species tree; for each node, Dxy split into mean pi (shared, ancestral)
                             and Da (accumulated after the split): absolute values, and as shares
                             (the Da share is Fst)
  fig_gene_distribution.svg  per-gene Dxy for the three PAT species pairs
  fig_chromosome_scan.svg    per-gene Dxy for the PAT pairs along the A. turgidum chromosomes
                             (genome used only for gene coordinates), with a 5-gene running mean

Per-gene values come from genes with >= --min-sites compared sites; L5892 (sex-linked) is shown
only where stated. Figures are SVG with editable text, plus PNG previews.
Usage (conda activate R_env): python divergence_plots.py
"""
import argparse
import csv
import os
import re
import statistics

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TS = "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats"
POS = f"{TS}/output/gene_quartet_map/gene_genome_positions.tsv"
FAI = "/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/inputs/aultur_renamed.fa.fai"

SPECIES = ["heterostichum", "androgynum", "palustre", "turgidum", "acuminatum"]
PAT = ["palustre", "turgidum", "acuminatum"]
# PAT pairs: fixed categorical order (validated palette, adjacent CVD dE >= 12.6)
PAIRS = [("pal", "tur", "#257de0"), ("pal", "acu", "#f47230"), ("tur", "acu", "#00b894")]
FULL = {"pal": "palustre", "tur": "turgidum", "acu": "acuminatum"}
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
SHARED, NET = "#b8b8b8", "#257de0"          # stacked bar: mean pi (shared) / Da (net)

plt.rcParams.update({"svg.fonttype": "none", "font.family": "DejaVu Sans", "font.size": 9,
                     "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})


def read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def save(fig, out, name):
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("wrote", os.path.join(out, name + ".svg"))


def fig_pi(d, out):
    rows = {r["species"]: r for r in read(f"{d}/species_pi.tsv") if r["sample_set"] == "with_genome"}
    fig, ax = plt.subplots(figsize=(3.6, 2.6))
    for i, sp in enumerate(SPECIES):
        r = rows[sp]
        pi, lo, hi = float(r["pi"]), float(r["pi_lo95"]), float(r["pi_hi95"])
        col = NET if sp in PAT else INK2
        ax.plot([lo, hi], [i, i], color=col, lw=2, solid_capstyle="round")
        ax.plot(pi, i, "o", ms=8, color=col, mec="white", mew=1.5)
        ax.text(hi + 0.0004, i, f"{pi:.4f}  (n = {r['n']})", va="center", fontsize=8, color=INK)
    ax.set_yticks(range(len(SPECIES)), [f"A. {s}" for s in SPECIES], fontstyle="italic")
    ax.invert_yaxis()
    ax.set_xlim(0, 0.0155)
    ax.set_xticks([0, 0.005, 0.010, 0.015])
    ax.set_xlabel("Nucleotide diversity π (95% CI, bootstrap over genes)")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title("Within-species diversity (PAT species in blue)", loc="left", fontsize=9, color=INK)
    save(fig, out, "fig_pi")


def fig_tree(d, out):
    nodes = read(f"{d}/node_divergence.tsv")
    fig = plt.figure(figsize=(10.0, 3.0))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.45, 1.6, 1.15], wspace=0.3)
    axt, axa, axr = (fig.add_subplot(gs[0, i]) for i in range(3))

    # tree (cladogram), leaves top to bottom, internal node depth = number of nested splits
    leaves = ["heterostichum", "androgynum", "palustre", "turgidum", "acuminatum"]
    y = {s: i for i, s in enumerate(leaves)}
    nodes_xy = {"turgidum+acuminatum": (3, 3.5), "PAT": (2, 2.75),
                "androgynum+PAT": (1, 1.875), "Aulacomnium": (0, 0.94)}
    children = {"turgidum+acuminatum": [(4, y["turgidum"]), (4, y["acuminatum"])],
                "PAT": [(4, y["palustre"]), nodes_xy["turgidum+acuminatum"]],
                "androgynum+PAT": [(4, y["androgynum"]), nodes_xy["PAT"]],
                "Aulacomnium": [(4, y["heterostichum"]), nodes_xy["androgynum+PAT"]]}
    for n, (x, yy) in nodes_xy.items():
        ys = [c[1] for c in children[n]]
        axt.plot([x, x], [min(ys), max(ys)], color=INK, lw=1.2)
        for cx, cy in children[n]:
            axt.plot([x, cx], [cy, cy], color=INK, lw=1.2)
    axt.plot([-0.4, 0], [nodes_xy["Aulacomnium"][1]] * 2, color=INK, lw=1.2)
    for s in leaves:
        axt.text(4.12, y[s], f"A. {s}", va="center", fontsize=8.5, fontstyle="italic", color=INK)
    order = ["turgidum+acuminatum", "PAT", "androgynum+PAT", "Aulacomnium"]
    for k, n in enumerate(order, 1):
        x, yy = nodes_xy[n]
        axt.plot(x, yy, "o", ms=13, color="white", mec=INK, mew=1, zorder=3)
        axt.text(x, yy, str(k), ha="center", va="center", fontsize=8, fontweight="bold", color=INK, zorder=4)
    axt.set_xlim(-0.5, 7.4)
    axt.set_ylim(4.6, -0.6)
    axt.axis("off")
    axt.set_title("Species tree (nodes 1–4)", loc="left", fontsize=9, color=INK)

    # bars: one row per node
    for ax in (axa, axr):
        ax.set_ylim(len(order) - 0.4, -0.6)
        ax.set_yticks(range(len(order)), [f"node {k}" for k in range(1, len(order) + 1)])
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    rows = {r["node"]: r for r in nodes}
    h = 0.55
    for k, n in enumerate(order):
        r = rows[n]
        mp, da, dxy = float(r["mean_pi"]), float(r["Da"]), float(r["Dxy"])
        fst = float(r["Fst"])
        axa.barh(k, mp, h, color=SHARED, edgecolor="white", lw=1)
        axa.barh(k, da, h, left=mp, color=NET, edgecolor="white", lw=1)
        axa.plot([float(r["Dxy_lo95"]), float(r["Dxy_hi95"])], [k, k], color=INK, lw=1)
        axa.text(max(dxy, float(r["Dxy_hi95"])) + 0.002, k, f"Dxy {dxy:.4f}", va="center", fontsize=8, color=INK)
        axr.barh(k, 1 - fst, h, color=SHARED, edgecolor="white", lw=1)
        axr.barh(k, fst, h, left=1 - fst, color=NET, edgecolor="white", lw=1)
        axr.text(1.02, k, f"Fst {fst:.2f}", va="center", fontsize=8, color=INK)
    axa.set_xlim(0, 0.105)
    axa.set_xlabel("Divergence between the two groups (per site)")
    axa.set_title("Dxy = mean π (shared) + Da (after split)", loc="left", fontsize=9, color=INK)
    axr.set_xlim(0, 1)
    axr.set_xticks([0, 0.5, 1])
    axr.set_xlabel("Share of Dxy")
    axr.set_title("Shares (Da share = Fst)", loc="left", fontsize=9, color=INK)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=SHARED, label="mean π within the two groups"),
                        Patch(color=NET, label="Da (net divergence)")],
               loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.6, -0.16), fontsize=8)
    save(fig, out, "fig_tree_divergence")


def per_gene(d, min_sites):
    out = {}
    for r in read(f"{d}/per_gene.tsv"):
        for a, b, _ in PAIRS:
            v, s = r[f"Dxy_{a}_{b}"], r[f"sites_{a}_{b}"]
            if v != "NA" and float(s) >= min_sites:
                out.setdefault((a, b), {})[r["gene"]] = float(v)
    return out


YMAX = 0.06   # per-gene panels: genes above this are drawn as a marker at the top edge


def fig_genes(d, out, min_sites, pooled):
    vals = per_gene(d, min_sites)
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    rng = np.random.default_rng(1)
    for i, (a, b, col) in enumerate(PAIRS):
        g = {k: v for k, v in vals[(a, b)].items() if k != "L5892"}
        y = np.array([v for v in g.values() if v <= YMAX])
        for gname, v in g.items():
            if v > YMAX:
                ax.plot(i, YMAX * 0.985, marker="^", ms=6, color=col, clip_on=False)
                ax.text(i + 0.08, YMAX * 0.985, f"{gname} ({v:.2f})", fontsize=7, color=INK2, va="center")
        parts = ax.violinplot(y, positions=[i], widths=0.75, showextrema=False)
        for p in parts["bodies"]:
            p.set_facecolor(col)
            p.set_alpha(0.18)
            p.set_edgecolor("none")
        ax.scatter(i + rng.uniform(-0.17, 0.17, y.size), y, s=9, color=col, alpha=0.75, lw=0)
        ax.plot([i - 0.3, i + 0.3], [pooled[(a, b)]] * 2, color=INK, lw=1.5)
        gname, v = min(g.items(), key=lambda kv: kv[1])                       # lowest gene
        ax.annotate(f"{gname} ({v:.4f})", (i, v), xytext=(i + 0.2, -0.0035), fontsize=7, color=INK2,
                    va="center", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5))
        ax.text(i - 0.42, YMAX * 0.92, f"n = {len(g)}", fontsize=7.5, color=INK2)
    ax.set_xticks(range(len(PAIRS)), [f"{FULL[a]}–\n{FULL[b]}" for a, b, _ in PAIRS], fontstyle="italic")
    ax.set_ylabel("Dxy per gene")
    ax.set_ylim(-0.006, YMAX)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_title(f"Per-gene Dxy between PAT species (genes with ≥{min_sites} compared sites; "
                 "bar = pooled Dxy;\n▲ = gene above the axis; L5892 not shown)", loc="left", fontsize=8.5, color=INK)
    save(fig, out, "fig_gene_distribution")


def fig_chrom(d, out, min_sites, pooled, window):
    vals = per_gene(d, min_sites)
    clen = {}
    for ln in open(FAI):
        c, n = ln.split("\t")[:2]
        m = re.match(r"Chr0*(\d+)$", c)
        if m:
            clen[int(m.group(1))] = int(n)
    pos = {}
    for r in read(POS):
        if r["genome"] != "S024":
            continue
        m = re.search(r"Chr0*(\d+)$", r["chrom"])
        if not m:
            continue
        # a gene with segments on two chromosomes keeps the one with more loci
        if r["gene"] not in pos or int(r["n_loci"]) > pos[r["gene"]][2]:
            pos[r["gene"]] = (int(m.group(1)), (int(r["start"]) + int(r["end"])) / 2, int(r["n_loci"]))
    offs, x0 = {}, 0
    for c in sorted(clen):
        offs[c] = x0
        x0 += clen[c] + 4e6
    fig, axes = plt.subplots(len(PAIRS), 1, figsize=(9.5, 5.6), sharex=True)
    for ax, (a, b, col) in zip(axes, PAIRS):
        for c in sorted(clen):
            if c % 2 == 0:
                ax.axvspan(offs[c] / 1e6, (offs[c] + clen[c]) / 1e6, color="#f3f3f3", lw=0)
        g = [(c, p, v) for gene, v in vals[(a, b)].items() if gene in pos and gene != "L5892"
             for c, p, _ in [pos[gene]]]
        for c in sorted(clen):
            pts = sorted((p, v) for cc, p, v in g if cc == c)
            if not pts:
                continue
            xs = np.array([(offs[c] + p) / 1e6 for p, _ in pts])
            ys = np.array([v for _, v in pts])
            ax.scatter(xs, ys, s=10, color=col, alpha=0.8, lw=0)
            if len(ys) >= window:
                k = np.ones(window) / window
                ax.plot(xs[window // 2: len(xs) - (window - 1) // 2], np.convolve(ys, k, "valid"),
                        color=INK, lw=1.2)
        ax.axhline(pooled[(a, b)], color=INK2, lw=0.8, ls=(0, (4, 3)))
        ax.text(1.005, 0.5, f"{FULL[a]}–\n{FULL[b]}", transform=ax.transAxes, fontsize=8.5,
                fontstyle="italic", va="center", color=INK)
        ax.set_ylabel("Dxy")
        ax.set_ylim(0, YMAX)
        for c, p, v in g:
            if v > YMAX:
                ax.plot((offs[c] + p) / 1e6, YMAX * 0.97, marker="^", ms=5, color=col, clip_on=False)
        if "L5892" in pos:
            c, p, _ = pos["L5892"]
            ax.axvline((offs[c] + p) / 1e6, color=INK2, lw=0.5, ls=":")
    axes[0].text((offs[11] + pos["L5892"][1]) / 1e6, axes[0].get_ylim()[1], " L5892 (not plotted)",
                 fontsize=7, color=INK2, va="top")
    axes[-1].set_xticks([(offs[c] + clen[c] / 2) / 1e6 for c in sorted(clen)],
                        [f"Chr{c}" + (" (U)" if c == 11 else "") for c in sorted(clen)], fontsize=8)
    axes[0].set_title(f"Per-gene Dxy along the A. turgidum chromosomes (genome used for gene positions only). "
                      f"Line: running mean of {window} neighbouring genes; dashed: pooled Dxy",
                      loc="left", fontsize=8.5, color=INK)
    save(fig, out, "fig_chromosome_scan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=f"{TS}/output/divergence")
    ap.add_argument("--min-sites", type=int, default=300)
    ap.add_argument("--window", type=int, default=5)
    a = ap.parse_args()
    pooled = {}
    for r in read(f"{a.dir}/pairwise_divergence.tsv"):
        if r["sample_set"] == "with_genome":
            pooled[(r["species1"][:3], r["species2"][:3])] = float(r["Dxy"])
    fig_pi(a.dir, a.dir)
    fig_tree(a.dir, a.dir)
    fig_genes(a.dir, a.dir, a.min_sites, pooled)
    fig_chrom(a.dir, a.dir, a.min_sites, pooled, a.window)


if __name__ == "__main__":
    main()
