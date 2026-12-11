#!/usr/bin/env python3
"""Visualise quartet support after collapsing low-support gene-tree branches.
Inputs : output/astral_collapse/scored_ufb{T}.tre (wastral -C --mode 4 -u 2 on gene trees with
         UFBoot < T branches collapsed; see collapse_gene_trees.py)
Outputs: output/astral_collapse/
  collapse_cladograms.svg  rooted ASTRAL tree, one panel per threshold; pies = q1/q2/q3, text = q1% (EN)
  collapse_trend.svg       q1, q2, q3 vs threshold for the species-level nodes of the
                           palustre-acuminatum-turgidum clade
  collapse_quartets.tsv    all values
Usage (conda activate R_env): python astral_collapse_plot.py
"""
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import treeutil as T
from astral_quartets import read_annotated, group_name, PIE_COLORS

D = "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/astral_collapse"
THR = [0, 10, 50, 80, 95]


def split_values(path):
    """{bipartition: (q1,q2,q3, EN)} from a wastral -u 2 annotated tree."""
    t, ann = read_annotated(path)
    tips = frozenset(t.leaf_names())
    cs = T.clade_sets(t)
    out = {}
    for n in t.traverse():
        if n.is_leaf() or n.parent is None or not (n.label or "").startswith("A"):
            continue
        d = ann[int(n.label[1:])]
        out[frozenset([cs[n], tips - cs[n]])] = ([float(d[k]) for k in ("q1", "q2", "q3")],
                                                 sum(float(d[k]) for k in ("f1", "f2", "f3")))
    return t, tips, out


vals = {}
for thr in THR:
    t, tips, vals[thr] = split_values(f"{D}/scored_ufb{thr}.tre")
og = frozenset(T.outgroup_of(t))
rooted = T.ladderize(T.root_on(t, og))
rcs = T.clade_sets(rooted)
nid, k = {}, 0
for n in rooted.traverse():
    if not n.is_leaf():
        k += 1
        nid[n] = f"N{k}"
branches = [n for n in rooted.traverse() if not n.is_leaf() and n.parent is not None
            and not (n.parent.parent is None and rcs[n] & og)]
key = {n: frozenset([rcs[n], tips - rcs[n]]) for n in branches}

with open(f"{D}/collapse_quartets.tsv", "w") as fh:
    fh.write("node\tclade\t" + "\t".join(f"q1_{x}\tq2_{x}\tq3_{x}\tEN_{x}" for x in THR) + "\n")
    for n in branches:
        cells = []
        for thr in THR:
            q, en = vals[thr].get(key[n], ([float("nan")] * 3, float("nan")))
            cells += [f"{v:.3f}" for v in q] + [f"{en:.0f}"]
        fh.write(f"{nid[n]}\t{group_name(rcs[n], tips)}\t" + "\t".join(cells) + "\n")

# --- panel figure: one cladogram per threshold
fig, axes = plt.subplots(1, len(THR), figsize=(6.2 * len(THR), 8.5))
fig.patch.set_facecolor(T.SURFACE)
for ax, thr in zip(axes, THR):
    pies, text = {}, {}
    for n in branches:
        if key[n] in vals[thr]:
            q, en = vals[thr][key[n]]
            pies[n] = q
            text[n] = f"{nid[n]} {q[0] * 100:.0f}% ({en:.0f})"
    title = "No collapsing" if thr == 0 else f"UFBoot < {thr} collapsed"
    T.draw_cladogram(ax, rooted, node_text=text, node_pies=pies, pie_colors=PIE_COLORS, pie_size=13,
                     title=title, text_fontsize=5.5, tip_fontsize=6.5, tip_space=7.5)
handles = [Patch(facecolor=c, edgecolor="#d0cfca", label=l) for c, l in zip(
    PIE_COLORS, ["q1: species-tree topology", "q2: alternative 1", "q3: alternative 2"])]
fig.legend(handles=handles, loc="lower left", ncol=3, frameon=False, fontsize=8,
           title="Node text: ID  q1 (effective number of gene trees informative for the branch)",
           title_fontsize=8)
T.save(fig, f"{D}/collapse_cladograms")
plt.close(fig)

# --- trend figure for the species-level APT nodes
species_of = lambda s: {T.display_species(x) for x in s}
want = {}
for n in branches:
    sp = species_of(rcs[n])
    names = {frozenset(["Aulacomnium_turgidum", "Aulacomnium_acuminatum"]): "turgidum + acuminatum"}
    whole = lambda s: rcs[n] == {x for x in tips if T.display_species(x) == s}
    if frozenset(sp) in names and rcs[n] == {x for x in tips if T.display_species(x) in sp}:
        want[names[frozenset(sp)]] = n
    for s in ("Aulacomnium_palustre", "Aulacomnium_turgidum", "Aulacomnium_acuminatum"):
        if sp == {s} and whole(s):
            want[s.split("_")[1]] = n
order = [x for x in ("turgidum + acuminatum", "palustre", "acuminatum", "turgidum") if x in want]
fig, axes = plt.subplots(1, len(order), figsize=(2.6 * len(order), 2.8), sharey=True)
fig.patch.set_facecolor(T.SURFACE)
xs = range(len(THR))
for ax, nm in zip(axes, order):
    n = want[nm]
    for i, (lab, col) in enumerate(zip(["q1", "q2", "q3"], PIE_COLORS)):
        ax.plot(xs, [vals[t][key[n]][0][i] for t in THR], "o-", color=col, ms=3.5, lw=1.3, label=lab)
    for x, t in zip(xs, THR):
        ax.annotate(f"{vals[t][key[n]][1]:.0f}", (x, 0.02), ha="center", fontsize=6, color=T.INK2)
    ax.axhline(1 / 3, color="#bbbbbb", lw=0.8, ls=":")
    ax.set_title(f"{nid[n]}  " + (nm if "+" in nm else f"A. {nm}"), fontsize=8, style="italic", loc="left")
    ax.set_xticks(list(xs)); ax.set_xticklabels(["none"] + [f"<{t}" for t in THR[1:]], fontsize=7)
    ax.set_xlabel("UFBoot collapsed", fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylim(0, 1)
axes[0].set_ylabel("Quartet frequency", fontsize=8)
axes[0].legend(frameon=False, fontsize=7, loc="upper left")
fig.text(0.01, -0.02, "Numbers above the x-axis: effective number of gene trees informative for the branch. "
         "Dotted line: 1/3 (no signal).", fontsize=6.5, color=T.INK2)
fig.tight_layout()
T.save(fig, f"{D}/collapse_trend")
print("done:", order)
