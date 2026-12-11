#!/usr/bin/env python3
"""Link plot: the same GoFlag gene in androgynum (S022, top) and turgidum (S024, bottom) joined by
a line coloured by its quartet class at the palustre | (turgidum + acuminatum) branch.

androgynum chromosomes are placed above their turgidum partner (chromosome sharing most genes) and
drawn reversed when gene order runs the other way (gene_quartet_karyotype.chromosome_pairs), so
parallel lines = conserved order; a line leaving its column = gene on a non-partner chromosome.
--no-flip keeps the original androgynum orientation (reversed chromosomes then show crossing lines).

Usage (conda activate R_env):  python gene_quartet_links.py [--no-flip]
Output: <out>/gene_quartet_links[_noflip].svg
"""
import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path

import treeutil as T
from gene_quartet_karyotype import (CHR_FILL, CLASSES, COLORS, GENOMES, chrom_lengths, chromosome_pairs,
                                    legend)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--positions", default="../output/gene_quartet_map/gene_genome_positions.tsv")
    ap.add_argument("--out", default="../output/gene_quartet_map")
    ap.add_argument("--no-flip", action="store_true")
    a = ap.parse_args()

    pos = list(csv.DictReader(open(a.positions), delimiter="\t"))
    data = {}
    for sid, label, fai in GENOMES:
        chroms = chrom_lengths(fai)
        names = {n for n, _ in chroms.values()}
        genes = [{"gene": r["gene"], "chrom": r["chrom"],
                  "class": r["class"] if r["class"] in CLASSES else "missing",
                  "mid": (int(r["start"]) + int(r["end"])) / 2}
                 for r in pos if r["genome"] == sid and r["chrom"] in names]
        data[label] = (chroms, genes)
    ch_a, g_a = data["androgynum"]
    ch_t, g_t = data["turgidum"]
    pairs = chromosome_pairs(g_a, g_t, ch_a, ch_t)

    # one column per turgidum chromosome; its androgynum partner(s) on top, starting at the same x
    gap = 3e6
    slot_x, x = {}, 0.0
    partners = {tk: [ak for ak, (rk, _, _) in pairs.items() if rk == tk] for tk in ch_t}
    for tk, (_, tlen) in ch_t.items():
        alen = sum(ch_a[ak][1] for ak in partners[tk])
        slot_x[tk] = x
        x += max(tlen, alen) + gap
    a_x, a_flip = {}, {}
    for tk in ch_t:
        ax0 = slot_x[tk]
        for ak in partners[tk]:
            a_x[ak] = ax0
            a_flip[ak] = (pairs[ak][2] < 0) and not a.no_flip
            ax0 += ch_a[ak][1] + gap / 3
    for ak in ch_a:                       # androgynum chromosomes without a partner: at the end
        if ak not in a_x:
            a_x[ak], a_flip[ak] = x, False
            x += ch_a[ak][1] + gap
    total = x

    y_a, y_t, h = 1.0, 0.0, 0.07
    fig = plt.figure(figsize=(16, 5.2))
    ax = fig.add_axes([0.03, 0.22, 0.95, 0.66])
    ax.set_facecolor("none")

    def a_pos(g):
        k = next(k for k, (n, _) in ch_a.items() if n == g["chrom"])
        length = ch_a[k][1]
        return a_x[k] + (length - g["mid"] if a_flip[k] else g["mid"])

    def t_pos(g):
        k = next(k for k, (n, _) in ch_t.items() if n == g["chrom"])
        return slot_x[k] + g["mid"]

    for k, (_, length) in ch_t.items():
        ax.add_patch(Rectangle((slot_x[k], y_t - h), length, h, facecolor=CHR_FILL, edgecolor="#9a9a96", lw=0.6))
        ax.text(slot_x[k] + length / 2, y_t - h - 0.04, k, ha="center", va="top", fontsize=8, color=T.INK)
    for k, (_, length) in ch_a.items():
        ax.add_patch(Rectangle((a_x[k], y_a), length, h, facecolor=CHR_FILL, edgecolor="#9a9a96", lw=0.6))
        ax.text(a_x[k] + length / 2, y_a + h + 0.04, k + (" (rev.)" if a_flip[k] else ""),
                ha="center", va="bottom", fontsize=8, color=T.INK)
    ax.text(-gap / 2, y_a + h / 2, "A. androgynum\n(S022)", ha="right", va="center", fontsize=8.5,
            style="italic", color=T.INK)
    ax.text(-gap / 2, y_t - h / 2, "A. turgidum\n(S024)", ha="right", va="center", fontsize=8.5,
            style="italic", color=T.INK)

    tpos = {g["gene"]: g for g in g_t}
    n_link, off = 0, []
    order = {"missing": 0, "unresolved": 1, "q1": 2, "q2": 3, "q3": 4}   # draw conflicts on top
    for g in sorted(g_a, key=lambda g: order[g["class"]]):
        if g["gene"] not in tpos:
            continue
        t = tpos[g["gene"]]
        xa, xt = a_pos(g), t_pos(t)
        verts = [(xt, y_t), (xt, 0.5), (xa, 0.5), (xa, y_a)]
        path = Path(verts, [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
        ax.add_patch(PathPatch(path, facecolor="none", edgecolor=COLORS[g["class"]], lw=0.9, alpha=0.85))
        for xx, yy in ((xa, y_a), (xt, y_t - h)):
            ax.add_patch(Rectangle((xx - 0.08e6, yy), 0.16e6, h, facecolor=COLORS[g["class"]], edgecolor="none"))
        n_link += 1
        ak = next(k for k, (n, _) in ch_a.items() if n == g["chrom"])
        tk = next(k for k, (n, _) in ch_t.items() if n == t["chrom"])
        if pairs.get(ak, (None,))[0] != tk:
            off.append(f"{g['gene']} (and {ak} / tur {tk})")

    ax.set_xlim(-gap, total)
    ax.set_ylim(y_t - h - 0.2, y_a + h + 0.2)
    ax.axis("off")
    flip_note = ("androgynum chromosomes placed above their turgidum partner; '(rev.)' = drawn reversed"
                 if not a.no_flip else "androgynum chromosomes placed above their turgidum partner, original orientation")
    ax.set_title(f"{n_link} GoFlag genes found in both genomes, coloured by quartet topology at "
                 f"palustre | (turgidum + acuminatum)\n{flip_note}; "
                 f"genes off the partner chromosome: {', '.join(off) if off else 'none'}",
                 loc="left", fontsize=9, color=T.INK)
    legend(fig, [c for c in CLASSES if any(g["class"] == c for g in g_a)], 0.0)
    name = "gene_quartet_links" + ("_noflip" if a.no_flip else "")
    T.save(fig, os.path.join(a.out, name))
    plt.close(fig)
    print(f"[links] {n_link} links -> {a.out}/{name}.svg; off-partner: {len(off)}")


if __name__ == "__main__":
    main()
