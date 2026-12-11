#!/usr/bin/env python3
"""GoFlag genes on the androgynum (S022) and turgidum (S024) chromosomes, coloured by the quartet
topology each gene tree supports at the palustre | (turgidum + acuminatum) branch
(gene_quartet_class.py -> gene_genome_positions.py -> this script).

Two figures per genome (SVG, editable text):
  gene_quartet_karyotype_<genome>.svg : every gene as a tick at its true position; ticks that would
        overlap are stacked in rows above the chromosome, so no gene is hidden.
  gene_quartet_windows_<genome>.svg   : chromosomes cut into --window-mb windows; each window is a
        stacked bar of the share of q1 / q2 / q3 / unresolved genes (genes with a missing species
        are left out); the number above the bar is the gene count.

  q1 = turgidum+acuminatum | palustre+others   (species tree)
  q2 = turgidum+palustre   | acuminatum+others
  q3 = acuminatum+palustre | turgidum+others

Usage (conda activate R_env):
  python gene_quartet_karyotype.py [--window-mb 2] [--labels]
"""
import argparse
import csv
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

import treeutil as T

GENOMES = [("S022", "androgynum",
            "/blue/mcdaniel/seyeonkim/synteny/aulacomnium/genome_input/auland/auland_renamed.fa.fai"),
           ("S024", "turgidum",
            "/blue/mcdaniel/seyeonkim/synteny/aulacomnium/genome_input/aultur/aultur_renamed.fa.fai")]
CLASSES = ["q1", "q2", "q3", "unresolved", "missing"]
COLORS = {"q1": "#4D94FF", "q2": "#FF4D4D", "q3": "#FFD700", "unresolved": "#cae884", "missing": "#BDBDBD"}
LABELS = {"q1": "q1  turgidum+acuminatum | palustre+others (species tree)",
          "q2": "q2  turgidum+palustre | acuminatum+others",
          "q3": "q3  acuminatum+palustre | turgidum+others",
          "unresolved": "unresolved (tie)",
          "missing": "missing species in gene tree"}
CHR_FILL = "#ECECEA"


def chrom_lengths(fai):
    out = {}
    for ln in open(fai):
        name, length = ln.split("\t")[:2]
        m = re.search(r"_Chr(\d+)$", name)
        if m:
            out[int(m.group(1))] = (name, int(length))
    return {f"Chr{n}": v for n, v in sorted(out.items())}


def spearman(a, b):
    def rank(x):
        r = [0] * len(x)
        for i, k in enumerate(sorted(range(len(x)), key=lambda k: x[k])):
            r[k] = i
        return r
    a, b = rank(a), rank(b)
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    den = (sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / den if den else 0.0


def chromosome_pairs(genes_q, genes_r, chroms_q, chroms_r):
    """For each query chromosome: reference partner (chromosome sharing most genes) and orientation
    (Spearman rho of positions of the shared genes; < 0 = reversed). -> {qkey: (rkey, n, rho)}"""
    rpos = {g["gene"]: g for g in genes_r}
    rname2key = {name: k for k, (name, _) in chroms_r.items()}
    out = {}
    for qk, (qname, _) in chroms_q.items():
        shared = [(g, rpos[g["gene"]]) for g in genes_q if g["chrom"] == qname and g["gene"] in rpos]
        if not shared:
            continue
        cnt = {}
        for _, r in shared:
            cnt[r["chrom"]] = cnt.get(r["chrom"], 0) + 1
        rname = max(cnt, key=cnt.get)
        sh = [(q, r) for q, r in shared if r["chrom"] == rname]
        rho = spearman([q["mid"] for q, _ in sh], [r["mid"] for _, r in sh]) if len(sh) >= 3 else 1.0
        out[qk] = (rname2key[rname], len(sh), rho)
    return out


def align(chroms_q, genes_q, pairs, chroms_r, ref_label):
    """Reorder query chromosomes in reference order and flip reversed ones (display only)."""
    order = sorted(chroms_q, key=lambda k: (list(chroms_r).index(pairs[k][0]) if k in pairs else 99,
                                            int(k[3:])))
    new_chroms, flip = {}, {}
    for k in order:
        name, length = chroms_q[k]
        if k in pairs:
            rk, _, rho = pairs[k]
            flip[name] = rho < 0
            lab = f"{k}\n(= {ref_label} {rk}{', rev.' if rho < 0 else ''})"
        else:
            flip[name] = False
            lab = k
        new_chroms[lab] = (name, length)
    lengths = {name: length for name, length in chroms_q.values()}
    new_genes = [dict(g, mid=lengths[g["chrom"]] - g["mid"]) if flip.get(g["chrom"]) else dict(g)
                 for g in genes_q]
    return new_chroms, new_genes


def legend(fig, classes, y):
    h = [Patch(facecolor=COLORS[c], edgecolor="none", label=LABELS[c]) for c in classes]
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.06, y), frameon=False, fontsize=7.5, ncol=2)


def karyotype(sid, label, chroms, genes, out, tick_mb, show_labels, suffix="", note=""):
    maxlen = max(l for _, l in chroms.values())
    tick = tick_mb * 1e6
    # stack ticks: greedy level assignment per chromosome
    rows = {}
    for n, (name, _) in chroms.items():
        gs = sorted((g for g in genes if g["chrom"] == name), key=lambda g: g["mid"])
        ends = []
        for g in gs:
            lo = g["mid"] - tick / 2
            lvl = next((i for i, e in enumerate(ends) if e <= lo), len(ends))
            if lvl == len(ends):
                ends.append(0)
            ends[lvl] = g["mid"] + tick / 2 + (0.8e6 if show_labels else 0.05 * tick)
            g["lvl"] = lvl
        rows[n] = (gs, max(len(ends), 1))
    tick_h, bar_h, gap = 0.32, 0.30, 0.55
    total = sum(bar_h + lv * tick_h + gap for _, lv in rows.values())
    fig = plt.figure(figsize=(11, 1.8 + total * 0.42))
    ax = fig.add_axes([0.11, 0.17, 0.85, 0.75])
    ax.set_facecolor("none")
    y = 0
    for n in reversed(list(chroms)):
        name, length = chroms[n]
        gs, lv = rows[n]
        ax.add_patch(Rectangle((0, y), length / 1e6, bar_h, facecolor=CHR_FILL, edgecolor="#9a9a96", lw=0.6))
        ax.text(-0.6, y + bar_h / 2, n, ha="right", va="center", fontsize=8, color=T.INK)
        for g in gs:
            x0 = g["mid"] / 1e6 - tick_mb / 2
            if g["lvl"] == 0:   # first row: on the chromosome bar
                ax.add_patch(Rectangle((x0, y), tick_mb, bar_h, facecolor=COLORS[g["class"]], edgecolor="none"))
                ty = y + bar_h
            else:
                ty0 = y + bar_h + (g["lvl"] - 1) * tick_h + 0.04
                ax.add_patch(Rectangle((x0, ty0), tick_mb, tick_h - 0.06, facecolor=COLORS[g["class"]],
                                       edgecolor="none"))
                ax.plot([g["mid"] / 1e6] * 2, [y + bar_h, ty0], color="#c8c8c4", lw=0.3, zorder=0)
                ty = ty0 + tick_h - 0.06
            if show_labels:
                ax.text(g["mid"] / 1e6 + tick_mb / 2 + 0.05, ty - 0.05, g["gene"], fontsize=4.5,
                        ha="left", va="top", color=T.INK2)
        y += bar_h + (lv - 1) * tick_h + gap + 0.15
    ax.set_xlim(-0.2, maxlen / 1e6 * 1.01)
    ax.set_ylim(-0.3, y)
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.set_yticks([])
    ax.set_xlabel("Position (Mb)", fontsize=8, color=T.INK)
    ax.tick_params(axis="x", labelsize=7, colors=T.INK2)
    present = [c for c in CLASSES if any(g["class"] == c for g in genes)]
    counts = ", ".join(f"{c} {sum(g['class'] == c for g in genes)}" for c in present)
    ax.set_title(f"Aulacomnium {label} ({sid}): {len(genes)} GoFlag genes by quartet topology at "
                 f"palustre | (turgidum + acuminatum)\n{counts}; stacked ticks = genes too close to show side by side" + note,
                 loc="left", fontsize=9, color=T.INK)
    legend(fig, present, 0.0)
    T.save(fig, os.path.join(out, f"gene_quartet_karyotype_{label}{suffix}"))
    plt.close(fig)


def windows(sid, label, chroms, genes, out, win_mb, suffix="", note=""):
    win = win_mb * 1e6
    maxlen = max(l for _, l in chroms.values())
    cls = ["q1", "q2", "q3", "unresolved"]
    fig, axes = plt.subplots(len(chroms), 1, figsize=(11, 0.75 * len(chroms) + 1.2), sharex=True)
    rows = []
    for ax, (n, (name, length)) in zip(axes, chroms.items()):
        nb = int(length // win) + 1
        for b in range(nb):
            gs = [g for g in genes if g["chrom"] == name and b * win <= g["mid"] < (b + 1) * win
                  and g["class"] in cls]
            x0 = b * win_mb
            w = min(win_mb, length / 1e6 - x0)
            ax.add_patch(Rectangle((x0, 0), w, 1, facecolor=CHR_FILL, edgecolor="none", zorder=0))
            if gs:
                bottom = 0
                for c in cls:
                    f = sum(g["class"] == c for g in gs) / len(gs)
                    if f:
                        ax.add_patch(Rectangle((x0 + 0.04 * w, bottom), 0.92 * w, f, facecolor=COLORS[c],
                                               edgecolor="white", lw=0.3))
                    bottom += f
                ax.text(x0 + w / 2, 1.04, str(len(gs)), ha="center", va="bottom", fontsize=5.5, color=T.INK2)
            rows.append([sid, n.split("\n")[0], f"{x0:g}", f"{x0 + w:g}", len(gs)] +
                        [sum(g["class"] == c for g in gs) for c in cls])
        ax.set_facecolor("none")
        ax.set_xlim(0, maxlen / 1e6 * 1.005)
        ax.set_ylim(0, 1.3)
        ax.set_yticks([])
        ax.set_ylabel(n, rotation=0, ha="right", va="center", fontsize=8, color=T.INK)
        for s in ("left", "right", "top"):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis="x", labelsize=7, colors=T.INK2)
    axes[-1].set_xlabel("Position (Mb)", fontsize=8, color=T.INK)
    axes[0].set_title(f"Aulacomnium {label} ({sid}): share of genes per {win_mb:g} Mb window "
                      f"(number = genes in window; genes with a missing species excluded)" + note,
                      loc="left", fontsize=9, color=T.INK)
    fig.subplots_adjust(left=0.11, right=0.98, top=0.93, bottom=0.12, hspace=0.35)
    legend(fig, cls, 0.0)
    T.save(fig, os.path.join(out, f"gene_quartet_windows_{label}{suffix}"))
    plt.close(fig)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--positions", default="../output/gene_quartet_map/gene_genome_positions.tsv")
    ap.add_argument("--out", default="../output/gene_quartet_map")
    ap.add_argument("--window-mb", type=float, default=2.0)
    ap.add_argument("--tick-mb", type=float, default=0.12, help="displayed tick width (Mb)")
    ap.add_argument("--labels", action="store_true", help="write gene names next to ticks")
    a = ap.parse_args()

    pos = list(csv.DictReader(open(a.positions), delimiter="\t"))
    win_rows, data = [], {}
    for sid, label, fai in GENOMES:
        chroms = chrom_lengths(fai)
        names = {name for name, _ in chroms.values()}
        genes = [{"gene": r["gene"], "chrom": r["chrom"], "class": r["class"] if r["class"] in CLASSES else "missing",
                  "mid": (int(r["start"]) + int(r["end"])) / 2}
                 for r in pos if r["genome"] == sid and r["chrom"] in names]
        data[label] = (sid, chroms, genes)
        karyotype(sid, label, chroms, genes, a.out, a.tick_mb, a.labels)
        win_rows += windows(sid, label, chroms, genes, a.out, a.window_mb)
        print(f"[karyotype] {sid} {label}: {len(genes)} genes")

    # androgynum chromosomes reordered/flipped to match turgidum (display only)
    sid, ch_q, g_q = data["androgynum"]
    _, ch_r, g_r = data["turgidum"]
    pairs = chromosome_pairs(g_q, g_r, ch_q, ch_r)
    with open(os.path.join(a.out, "chromosome_pairs.tsv"), "w") as fh:
        fh.write("androgynum_chrom\tturgidum_chrom\tn_shared_genes\tspearman_rho\torientation\n")
        for k, (rk, n, rho) in pairs.items():
            fh.write(f"{k}\t{rk}\t{n}\t{rho:+.3f}\t{'reversed' if rho < 0 else 'same'}\n")
    ch_a, g_a = align(ch_q, g_q, pairs, ch_r, "tur")
    note = ("\nChromosomes reordered to match turgidum; 'rev.' = coordinates flipped "
            "(position = chromosome length - original position)")
    karyotype(sid, "androgynum", ch_a, g_a, a.out, a.tick_mb, a.labels, suffix="_aligned", note=note)
    windows(sid, "androgynum", ch_a, g_a, a.out, a.window_mb, suffix="_aligned", note=note)
    print("[karyotype] androgynum aligned to turgidum: " +
          ", ".join(f"{k}->{rk}{'(rev)' if rho < 0 else ''}" for k, (rk, n, rho) in pairs.items()))

    path = os.path.join(a.out, "gene_quartet_windows.tsv")
    with open(path, "w") as fh:
        fh.write("genome\tchrom\tstart_mb\tend_mb\tn_genes\tq1\tq2\tq3\tunresolved\n")
        for r in win_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"[karyotype] wrote SVGs and {path}")


if __name__ == "__main__":
    main()
