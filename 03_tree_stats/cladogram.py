#!/usr/bin/env python3
"""Rooted cladograms of the species trees (Mesochaete outgroup) with branch support,
plus a side-by-side concat vs ASTRAL comparison.

Outputs (in --out, default tree_stats/output/cladogram):
  <tree>.rooted.tre             rooted tree with branch lengths + support (for FigTree / iTOL)
  <tree>.rooted.cladogram.tre   rooted topology + support, no branch lengths
  <tree>.cladogram.pdf/png      cladogram, support at nodes
  concat_vs_astral.pdf/png      both cladograms; clades absent from the other tree highlighted
  concat_vs_astral.tsv          list of clades unique to each tree

Support shown: concat = SH-aLRT / aBayes / UFBoot (IQ-TREE label order);
ASTRAL = local posterior probability. Maximal support is left unlabelled.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import treeutil as T  # noqa: E402

DIFF_COLOR = "#e34948"      # branch leading to a clade not present in the other tree


def load_rooted(name):
    t = T.read_trees(T.SPECIES_TREES[name])[0]
    r = T.root_on(t, T.outgroup_of(t))
    if r is None:
        sys.exit(f"[cladogram] could not root {name} on Mesochaete")
    return T.ladderize(r)


def support_text(tree, name):
    out, maxed = {}, 0
    for n in tree.traverse():
        if n.is_leaf() or n.parent is None or n.label is None:
            continue
        if name == "astral":
            v = T.support(n.label)
            if v is None:
                continue
            if v >= 0.995:
                maxed += 1
                continue
            out[n] = f"{v:.2f}"
        else:
            parts = str(n.label).split("/")
            vals = [T.support(n.label, i) for i in range(len(parts))]
            if all(v is not None for v in vals) and vals == [100.0, 1.0, 100.0][:len(vals)]:
                maxed += 1
                continue
            out[n] = str(n.label)
    return out, maxed


SUPPORT_NOTE = {
    "concat": "Node labels: SH-aLRT / aBayes / UFBoot; unlabelled nodes = 100 / 1 / 100.",
    "astral": "Node labels: ASTRAL local posterior probability; unlabelled nodes = 1.00.",
}
TITLE = {"concat": "Concatenated ML tree (IQ-TREE, partitioned)",
         "astral": "ASTRAL species tree (wASTRAL, sample-level tips)"}


def ingroup_clades(tree):
    """Non-trivial clades of the rooted tree (excluding root, its children and tips)."""
    return {c for n, c in T.clade_sets(tree).items()
            if not n.is_leaf() and n.parent is not None and n.parent.parent is not None}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(T.OUT_DIR, "cladogram"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    trees = {k: load_rooted(k) for k in T.SPECIES_TREES}
    for name, tr in trees.items():
        with open(os.path.join(a.out, f"{name}.rooted.tre"), "w") as fh:
            fh.write(T.write_newick(tr, lengths=True, labels=True) + "\n")
        with open(os.path.join(a.out, f"{name}.rooted.cladogram.tre"), "w") as fh:
            fh.write(T.write_newick(tr, lengths=False, labels=True) + "\n")

        txt, maxed = support_text(tr, name)
        fig, ax = plt.subplots(figsize=(8, 8.5))
        fig.patch.set_facecolor(T.SURFACE)
        T.draw_cladogram(ax, tr, node_text=txt, title=TITLE[name],
                         subtitle=SUPPORT_NOTE[name] + "  " + T.MISLABEL_NOTE, text_fontsize=6.5)
        T.bottom_legends(fig, ax, [("Species", T.species_legend_handles(), True)])
        T.save(fig, os.path.join(a.out, f"{name}.cladogram"))
        plt.close(fig)
        print(f"[cladogram] {name}: {maxed} nodes with maximal support, {len(txt)} labelled")

    # ---- concat vs ASTRAL ----------------------------------------------------------------
    cl = {k: ingroup_clades(v) for k, v in trees.items()}
    only = {"concat": cl["concat"] - cl["astral"], "astral": cl["astral"] - cl["concat"]}
    with open(os.path.join(a.out, "concat_vs_astral.tsv"), "w") as fh:
        fh.write("tree\tclade_absent_from_other_tree\n")
        for k, s in only.items():
            for c in sorted(s, key=len):
                fh.write(f"{k}\t{','.join(sorted(T.parse_tip(t)[0] + ('_' + T.parse_tip(t)[1].split('_')[-1] if T.parse_tip(t)[0] == 'genome' else '') for t in c))}\n")
    n_shared = len(cl["concat"] & cl["astral"])
    print(f"[cladogram] concat vs ASTRAL: {n_shared} shared clades, "
          f"{len(only['concat'])} only in concat, {len(only['astral'])} only in ASTRAL")

    fig, axes = plt.subplots(1, 2, figsize=(15, 8.5))
    fig.patch.set_facecolor(T.SURFACE)
    for ax, name in zip(axes, ["concat", "astral"]):
        tr = trees[name]
        cs = T.clade_sets(tr)
        hl = {n: DIFF_COLOR for n, c in cs.items() if c in only[name]}
        txt, _ = support_text(tr, name)
        T.draw_cladogram(ax, tr, node_text=txt, highlight=hl, title=TITLE[name],
                         subtitle=SUPPORT_NOTE[name], text_fontsize=6)
    T.bottom_legends(fig, axes[0], [
        ("Species", T.species_legend_handles(), True),
        ("Branches", [Line2D([], [], color=DIFF_COLOR, lw=2.2,
                             label=f"Clade not in the other tree ({len(only['concat'])} / {len(only['astral'])})"),
                      Line2D([], [], color=T.INK, lw=1.2, label=f"Shared clade ({n_shared})")], False)])
    fig.text(0.01, 0.995, T.MISLABEL_NOTE, fontsize=6.5, color=T.INK2, va="top")
    T.save(fig, os.path.join(a.out, "concat_vs_astral"))
    plt.close(fig)
    print(f"[cladogram] wrote figures and rooted trees to {a.out}")


if __name__ == "__main__":
    main()
