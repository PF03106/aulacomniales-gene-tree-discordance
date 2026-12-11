#!/usr/bin/env python3
"""Two figure panels for the ASTRAL tree, saved as separate SVGs that line up side by side.

  Left  (figure_astral_quartets.svg)  : Mesochaete-rooted ASTRAL tree with wASTRAL quartet
                                        pies (q1/q2/q3, hybrid weighting) and, under the branch
                                        of every species-level node:
                                            gCF / sCF            (IQ-TREE 3 on the ASTRAL tree)
                                            SH-aLRT / aBayes / UFBoot   (concat tree, -bnni)
                                            ASTRAL branch length in coalescent units
  Right (figure_astral_cloudogram.svg, and figure_astral_cloudogram_no_highlight.svg without
         the red gene): mirrored cloudogram (root on the right, tips on the
                                        left): gene trees light grey, one highlighted gene in
                                        red, ASTRAL tree dark grey.

Both panels use the same canvas height, axes position and tip order, so the tips align when
the two SVGs are placed next to each other (left panel's tip labels sit between the trees).

Species-level nodes = clades made of complete species (inter-specific nodes and species
crown nodes). Within-species nodes get a pie but no numbers. IQ-TREE supports exist only for
clades also in the concatenated tree; a clade missing there is shown as "-".

Needs the outputs of astral_quartets.py (astral_hybrid.scored.tre) and gcf_scf
(astral.cf_summary.tsv).
"""
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import treeutil as T  # noqa: E402
import astral_quartets as AQ  # noqa: E402
import cloudogram as CG  # noqa: E402

PIE_COLORS = ["#4D94FF", "#FF4D4D", "#FFD700"]          # q1, q2, q3
GENE_GREY = "#b4b4b4"
SPECIES_GREY = "#262626"
HIGHLIGHT_RED = "#d62020"
FIG_H = 9.0                    # inches, both panels
AX_BOTTOM, AX_HEIGHT = 0.16, 0.80


def short(tips):
    return ",".join(sorted(T.parse_tip(t)[0] if T.parse_tip(t)[0] != "genome"
                           else T.display_species(t).split("_")[-1] + "_genome" for t in tips))


def species_level(clade, all_tips):
    """True if the clade is a union of complete species."""
    sps = {T.display_species(t) for t in clade}
    full = {t for t in all_tips if T.display_species(t) in sps}
    return set(clade) == full


def split_key(clade, tips):
    return frozenset([frozenset(clade), frozenset(tips - clade)])


def root_for_figure(tree):
    """Root on Mesochaete; if Mesochaete is not a clade, root on the smallest clade of the
    input tree that contains every Mesochaete tip (keeps intruders on the outgroup side)."""
    og = T.outgroup_of(tree)
    r = T.root_on(tree, og)
    if r is not None:
        return r, "Mesochaete"
    cands = [c for n, c in T.clade_sets(tree).items() if og <= c and n is not tree]
    best = min(cands, key=len)
    return T.root_on(tree, best), f"smallest clade containing Mesochaete ({len(best)} tips)"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(T.OUT_DIR, "figure"))
    ap.add_argument("--highlight", default="L5892", help="gene drawn in red on the cloudogram")
    ap.add_argument("--highlight-exclude", nargs="*", default=[],
                    help="tips (full names or sample IDs, e.g. P088_WB02) pruned from the red gene tree "
                         "before drawing, e.g. to drop an aberrant clade")
    ap.add_argument("--quartets", default=os.path.join(T.OUT_DIR, "astral_quartets", "astral_hybrid.scored.tre"))
    ap.add_argument("--cf", default=os.path.join(T.OUT_DIR, "gcf_scf", "astral.cf_summary.tsv"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    # ---- shared rooted ASTRAL tree (same tip order in both panels) ----------------------
    st = T.read_trees(T.SPECIES_TREES["astral"])[0]
    og = frozenset(T.outgroup_of(st))
    sp = T.ladderize(T.root_on(st, og))
    tips = frozenset(sp.leaf_names())
    leaves = sp.leaf_names()
    N = len(leaves)
    cs = T.clade_sets(sp)

    # ---- per-branch values ----------------------------------------------------------------
    native, ann = AQ.read_annotated(a.quartets)
    q_by_split = {}
    for n, c in T.clade_sets(native).items():
        if not n.is_leaf() and n.parent is not None and (n.label or "").startswith("A"):
            q_by_split[split_key(c, tips)] = ann[int(n.label[1:])]
    concat = T.read_trees(T.SPECIES_TREES["concat"])[0]
    iq_by_split = {split_key(c, tips): n.label for n, c in T.clade_sets(concat).items()
                   if not n.is_leaf() and n.parent is not None and n.label}
    cf_by_clade = {r["clade"]: r for r in csv.DictReader(open(a.cf), delimiter="\t")}

    pies, labels, rows = {}, {}, []
    for n in sp.traverse():
        if n.is_leaf() or n.parent is None:
            continue
        if n.parent.parent is None and (cs[n] & og):
            continue                                   # root branch: shown on the ingroup side
        key = split_key(cs[n], tips)
        d = q_by_split.get(key)
        if d is None:
            continue
        q = [max(0.0, float(d[k])) for k in ("q1", "q2", "q3")]   # wASTRAL can print -1e-15
        pies[n] = q
        if not species_level(cs[n], tips):
            continue
        cf = cf_by_clade.get(short(cs[n]), {})
        g, s = cf.get("gCF"), cf.get("sCF")
        iq = iq_by_split.get(key)
        cu = float(d.get("length", "nan"))
        line1 = f"{float(g):.0f} / {float(s):.0f}" if g and s else "- / -"
        if iq:
            sh, ab, uf = (iq.split("/") + ["", "", ""])[:3]
            line2 = f"{float(sh):.0f} / {float(ab):.2g} / {float(uf):.0f}"
        else:
            line2 = "-"
        line3 = f"{cu:.2f}"
        labels[n] = (line1, line2, line3)
        rows.append((short(cs[n]), line1, line2, line3, d.get("pp1"), *q))

    with open(os.path.join(a.out, "figure_astral_node_values.tsv"), "w") as fh:
        fh.write("clade\tgCF/sCF\tSH-aLRT/aBayes/UFBoot\tCU\tpp1\tq1\tq2\tq3\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    # ================================ LEFT PANEL =============================================
    fig = plt.figure(figsize=(8.8, FIG_H))
    fig.patch.set_facecolor(T.SURFACE)
    ax = fig.add_axes([0.02, AX_BOTTOM, 0.96, AX_HEIGHT])
    x, y = T.draw_cladogram(ax, sp, node_pies=pies, pie_colors=PIE_COLORS, pie_size=15, tip_space=4.6)
    ax.set_ylim(-0.6, N - 0.4)
    stroke = [pe.withStroke(linewidth=2.2, foreground=T.SURFACE)]
    for n, (l1, l2, l3) in labels.items():
        xm = (x[n.parent] + x[n]) / 2.0 - 0.12
        ax.annotate(f"{l1}\n{l2}\n{l3}", (xm, y[n]), xytext=(0, -3), textcoords="offset points",
                    ha="center", va="top", fontsize=5.2, linespacing=1.15, color=T.INK2,
                    path_effects=stroke, zorder=6)
    handles = [Patch(facecolor=c, edgecolor="#d0cfca", label=l) for c, l in zip(
        PIE_COLORS, ["q1: species-tree topology", "q2: alternative 1", "q3: alternative 2"])]
    leg = fig.legend(handles=handles, title="ASTRAL quartet support", loc="upper left",
                     bbox_to_anchor=(0.03, AX_BOTTOM - 0.005), frameon=False, fontsize=7, title_fontsize=7.5,
                     alignment="left")
    fig.text(0.40, AX_BOTTOM - 0.012,
             "Numbers under branches (species-level nodes):\n"
             "gCF / sCF (%)\n"
             "SH-aLRT / aBayes / UFBoot (concatenated IQ-TREE, -bnni)\n"
             "ASTRAL branch length (coalescent units)\n"
             "* mislabelled samples shown as A. palustre",
             fontsize=6.5, color=T.INK2, va="top", ha="left", linespacing=1.4)
    T.save(fig, os.path.join(a.out, "figure_astral_quartets"), tight=False)
    plt.close(fig)

    # ================================ RIGHT PANEL ============================================
    genes = CG.rooted_gene_trees(T.GENE_TREE_DIR)
    hl_tree, hl_root = None, None
    hl_file = os.path.join(T.GENE_TREE_DIR, f"{a.highlight}_supercontig_trim.treefile")
    hl_dropped = []
    if a.highlight.lower() != "none" and os.path.exists(hl_file):
        hl_raw = T.read_trees(hl_file)[0]
        if a.highlight_exclude:
            # prune the listed tips (exact tip name or sample ID such as P088_WB02)
            hl_dropped = [x for x in hl_raw.leaf_names()
                          if x in a.highlight_exclude or T.parse_tip(x)[0] in a.highlight_exclude]
            missing = [e for e in a.highlight_exclude
                       if e not in hl_raw.leaf_names() and e not in {T.parse_tip(x)[0] for x in hl_raw.leaf_names()}]
            if missing:
                print(f"[figure] WARNING: not in {a.highlight}: {', '.join(missing)}")
            hl_raw = T.prune(hl_raw, set(hl_raw.leaf_names()) - set(hl_dropped))
            print(f"[figure] {a.highlight}: removed {len(hl_dropped)} tips before rooting")
        hl_tree, hl_root = root_for_figure(hl_raw)
        genes.pop(a.highlight, None)
    else:
        print(f"[figure] WARNING: {hl_file} not found; no highlighted gene")

    ypos = {name: N - 1 - i for i, name in enumerate(leaves)}

    def mirrored(tree):
        return [((1 - x0, y0), (1 - x1, y1)) for (x0, y0), (x1, y1) in CG.segments(tree, ypos, N)]

    def right_panel(hl_tree, hl_root, fname):
        fig = plt.figure(figsize=(4.6, FIG_H))
        fig.patch.set_facecolor(T.SURFACE)
        ax = fig.add_axes([0.04, AX_BOTTOM, 0.92, AX_HEIGHT])
        segs = [s for g in genes.values() for s in mirrored(g)]
        ax.add_collection(LineCollection(segs, colors=GENE_GREY, linewidths=0.9, alpha=0.10, zorder=1,
                                         capstyle="round"))
        lc = LineCollection(mirrored(sp), colors=SPECIES_GREY, linewidths=2.0, zorder=3, capstyle="round")
        lc.set_path_effects([pe.Stroke(linewidth=3.6, foreground=T.SURFACE), pe.Normal()])
        ax.add_collection(lc)
        if hl_tree is not None:
            ax.add_collection(LineCollection(mirrored(hl_tree), colors=HIGHLIGHT_RED, linewidths=1.3,
                                             zorder=4, capstyle="round"))
        for name in leaves:
            ax.scatter([0], [ypos[name]], s=22, color=T.SPECIES_COLORS.get(T.display_species(name), T.INK2),
                       edgecolors=T.SURFACE, linewidths=1.0, zorder=5)
        ax.set_xlim(-0.04, 1.02)
        ax.set_ylim(-0.6, N - 0.4)
        ax.axis("off")
        handles = [Line2D([], [], color=GENE_GREY, lw=1.5, label=f"Gene trees ({len(genes)})")]
        if hl_tree is not None:
            handles.append(Line2D([], [], color=HIGHLIGHT_RED, lw=1.3, label=a.highlight))
        handles.append(Line2D([], [], color=SPECIES_GREY, lw=2.0, label="ASTRAL species tree"))
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.04, AX_BOTTOM - 0.005),
                   frameon=False, fontsize=7)
        note = "Gene trees rooted on Mesochaete (topology only)."
        if hl_tree is not None and hl_dropped:
            ids = sorted(T.parse_tip(x)[0] for x in hl_dropped)
            rows = [", ".join(ids[i:i + 4]) for i in range(0, len(ids), 4)]
            note += f"\n{a.highlight}: {len(hl_dropped)} samples removed:\n  " + ",\n  ".join(rows)
        if hl_tree is not None and hl_root != "Mesochaete":
            note += f"\n{a.highlight} rooted on the {hl_root}."
        fig.text(0.05, AX_BOTTOM - 0.075 - (0.0 if hl_tree is not None else -0.027), note,
                 fontsize=6.2, color=T.INK2, va="top")
        T.save(fig, os.path.join(a.out, fname), tight=False)
        plt.close(fig)

    if hl_tree is not None:
        right_panel(hl_tree, hl_root, "figure_astral_cloudogram")
    right_panel(None, None, "figure_astral_cloudogram_no_highlight")
    print(f"[figure] {len(labels)} labelled species-level nodes, {len(pies)} pies; "
          f"{len(genes)} grey gene trees; {a.highlight}: {hl_root}")
    print(f"[figure] wrote {a.out}/figure_astral_quartets.svg, figure_astral_cloudogram.svg "
          f"(highlight) and figure_astral_cloudogram_no_highlight.svg")


if __name__ == "__main__":
    main()
