#!/usr/bin/env python3
"""Cloudogram (DensiTree-style): all rooted gene trees drawn faintly, the species tree
drawn on top in bold, so gene-tree / species-tree discordance is visible at a glance.

Layout (cladogram, topology only): tips are fixed in the order of the ladderized species
tree; every node sits at x = 1 - (tips below - 1) / (N - 1), so a clade of a given size has
the same depth in every tree, and branches are straight lines (DensiTree style). Gene trees
are rooted on Mesochaete; trees that cannot be rooted are left out.

Two levels:
  sample  : all 24 tips as in the data
  species : one sample per species drawn at random (fixed seed) from each gene tree, then
            the tree is pruned to species (mislabelled samples counted as A. palustre).
            Gene trees whose species-level topology equals the species tree (restricted to
            the species present) are drawn in a second colour.

Outputs (in --out, default tree_stats/output/cloudogram):
  <tree>_<level>.cloudogram.svg   <tree> = concat | astral
  <tree>_species.gene_topologies.tsv   species-level topology of every gene tree + match flag
"""
import argparse
import os
import random
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import treeutil as T  # noqa: E402

MATCH_COLOR = "#2a78d6"     # gene trees matching the species tree
OTHER_COLOR = "#eb6834"     # discordant gene trees
CLOUD_COLOR = "#2a78d6"     # sample level (single colour)


def rooted_gene_trees(gene_dir):
    out = {}
    for f in sorted(os.listdir(gene_dir)):
        if not f.endswith(".treefile"):
            continue
        t = T.read_trees(os.path.join(gene_dir, f))[0]
        og = T.outgroup_of(t)
        r = T.root_on(t, og) if og else None
        if r is not None:
            out[f.replace("_supercontig_trim.treefile", "")] = r
    return out


def segments(tree, ypos, N, dy=0.0):
    """Straight parent->child segments in cladogram coordinates (whole tree shifted by dy)."""
    x, y, nb = {}, {}, {}
    for n in tree.traverse("post"):
        if n.is_leaf():
            nb[n] = 1
            y[n] = ypos[n.name] + dy
        else:
            nb[n] = sum(nb[c] for c in n.children)
            y[n] = sum(y[c] for c in n.children) / len(n.children)
        x[n] = 1.0 - (nb[n] - 1) / (N - 1)
    segs = [((x[n.parent], y[n.parent]), (x[n], y[n])) for n in tree.traverse() if n.parent is not None]
    return segs


def rooted_clades(tree):
    """Clades (as frozensets) of a rooted tree, excluding root and tips."""
    return {c for n, c in T.clade_sets(tree).items() if not n.is_leaf() and n.parent is not None}


def to_species(tree, rng):
    """Pick one sample per species, prune, rename tips to the (corrected) species name."""
    by_sp = {}
    for tip in tree.leaf_names():
        by_sp.setdefault(T.display_species(tip), []).append(tip)
    pick = {sp: rng.choice(sorted(tips)) for sp, tips in by_sp.items()}
    p = T.prune(tree, set(pick.values()))
    if p is None:
        return None
    rename = {v: k for k, v in pick.items()}
    for lf in p.leaves():
        lf.name = rename[lf.name]
    return p


def species_level_tree(sp_tree):
    """Species-level species tree: every species must be monophyletic in the sample-level tree."""
    cs = T.clade_sets(sp_tree)
    tips = sp_tree.leaf_names()
    for sp in {T.display_species(t) for t in tips}:
        members = frozenset(t for t in tips if T.display_species(t) == sp)
        if len(members) > 1 and members not in cs.values():
            sys.exit(f"[cloudogram] {sp} is not monophyletic in the species tree")
    return to_species(sp_tree, random.Random(0))


def draw(ax, sp, genes, colors, tip_labeler, title, subtitle, jitter=0.0, sp_lw=2.2):
    """jitter: each gene tree is shifted vertically by a random amount in [-jitter, jitter]
    so identical topologies form a visible band instead of one line."""
    from matplotlib.collections import LineCollection
    import matplotlib.patheffects as pe

    leaves = sp.leaf_names()
    N = len(leaves)
    ypos = {name: N - 1 - i for i, name in enumerate(leaves)}
    alpha = max(0.025, min(0.25, 6.0 / max(1, len(genes))))
    if jitter:
        alpha = max(alpha, 0.12)
    jr = random.Random(7)
    shift = [jr.uniform(-jitter, jitter) if jitter else 0.0 for _ in genes]
    # draw discordant first, matching last, so the minority colour is not buried
    for col in sorted(set(colors), key=lambda c: c == MATCH_COLOR):
        segs = []
        for g, c, dy in zip(genes, colors, shift):
            if c == col:
                segs.extend(segments(g, ypos, N, dy))
        ax.add_collection(LineCollection(segs, colors=col, linewidths=0.9, alpha=alpha, zorder=1,
                                         capstyle="round"))
    lc = LineCollection(segments(sp, ypos, N), colors=T.INK, linewidths=sp_lw, zorder=3, capstyle="round")
    lc.set_path_effects([pe.Stroke(linewidth=sp_lw + 2, foreground=T.SURFACE), pe.Normal()])
    ax.add_collection(lc)
    for name in leaves:
        tip_labeler(ax, 1.0, ypos[name], name)
    ax.set_xlim(-0.02, 1.45)
    ax.set_ylim(-0.8, N - 0.2)
    ax.axis("off")
    ax.set_title(title, loc="left", fontsize=10, color=T.INK, pad=16)
    ax.text(0, 1.0, subtitle, transform=ax.transAxes, fontsize=6.5, color=T.INK2, va="bottom")


def sample_labeler(ax, x, y, tip):
    sp = T.display_species(tip)
    ax.scatter([x], [y], s=26, color=T.SPECIES_COLORS.get(sp, T.INK2), edgecolors=T.SURFACE,
               linewidths=1.0, zorder=4)
    T.tip_text(ax, x + 0.02, y, tip, 8)


def species_labeler(ax, x, y, sp):
    ax.scatter([x], [y], s=34, color=T.SPECIES_COLORS.get(sp, T.INK2), edgecolors=T.SURFACE,
               linewidths=1.0, zorder=4)
    ax.text(x + 0.02, y, sp.replace("_", " "), fontsize=9, style="italic", va="center",
            ha="left", color=T.INK)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(T.OUT_DIR, "cloudogram"))
    ap.add_argument("--gene-dir", default=T.GENE_TREE_DIR)
    ap.add_argument("--seed", type=int, default=1, help="seed for the one-sample-per-species draw")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    genes = rooted_gene_trees(a.gene_dir)
    names = list(genes)
    print(f"[cloudogram] {len(genes)} gene trees rooted on Mesochaete")

    for tname, path in T.SPECIES_TREES.items():
        st = T.read_trees(path)[0]
        sp = T.ladderize(T.root_on(st, T.outgroup_of(st)))

        # ---- sample level ------------------------------------------------------------------
        fig, ax = plt.subplots(figsize=(8, 8.5))
        fig.patch.set_facecolor(T.SURFACE)
        draw(ax, sp, [genes[g] for g in names], [CLOUD_COLOR] * len(names), sample_labeler,
             title=f"Gene trees ({len(names)}) and the {tname} species tree, sample level",
             subtitle="Faint: rooted gene trees (topology only). Bold: species tree.  " + T.MISLABEL_NOTE)
        T.bottom_legends(fig, ax, [("Species", T.species_legend_handles(), True)])
        T.save(fig, os.path.join(a.out, f"{tname}_sample.cloudogram"))
        plt.close(fig)

        # ---- species level -----------------------------------------------------------------
        sps = T.ladderize(species_level_tree(sp))
        sp_cl = rooted_clades(sps)
        rng = random.Random(a.seed)
        sp_genes, colors, rows = [], [], []
        topo_count = Counter()
        for g in names:
            p = to_species(genes[g], rng)
            if p is None:
                continue
            present = frozenset(p.leaf_names())
            expect = {c & present for c in sp_cl if len(c & present) > 1 and (c & present) != present}
            got = {c for c in rooted_clades(p) if c != present}
            match = got == expect
            topo = T.write_newick(T.ladderize(p), lengths=False, labels=False)
            topo_count[topo] += 1
            sp_genes.append(p)
            colors.append(MATCH_COLOR if match else OTHER_COLOR)
            rows.append((g, len(present), match, topo))
        n_match = sum(c == MATCH_COLOR for c in colors)
        with open(os.path.join(a.out, f"{tname}_species.gene_topologies.tsv"), "w") as fh:
            fh.write("gene\tn_species\tmatches_species_tree\tspecies_level_topology\n")
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")

        fig, ax = plt.subplots(figsize=(7, 4.2))
        fig.patch.set_facecolor(T.SURFACE)
        draw(ax, sps, sp_genes, colors, species_labeler,
             title=f"Gene trees ({len(sp_genes)}) and the {tname} species tree, species level",
             subtitle=f"One random sample per species per gene tree (seed {a.seed}); mislabelled samples "
                      f"counted as A. palustre. Gene trees slightly offset vertically so identical ones form a band.",
             jitter=0.18, sp_lw=1.6)
        handles = [Line2D([], [], color=MATCH_COLOR, lw=2, label=f"Same topology as species tree ({n_match})"),
                   Line2D([], [], color=OTHER_COLOR, lw=2,
                          label=f"Different topology ({len(sp_genes) - n_match})"),
                   Line2D([], [], color=T.INK, lw=2.2, label="Species tree")]
        T.bottom_legends(fig, ax, [("Gene trees", handles, False)])
        T.save(fig, os.path.join(a.out, f"{tname}_species.cloudogram"))
        plt.close(fig)
        print(f"[cloudogram] {tname}: species level {n_match}/{len(sp_genes)} gene trees match the "
              f"species tree; {len(topo_count)} distinct species-level topologies")


if __name__ == "__main__":
    main()
