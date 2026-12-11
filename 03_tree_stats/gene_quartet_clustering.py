#!/usr/bin/env python3
"""Permutation test: are genes with the same quartet class (q1 / q2 / q3 at the
palustre | (turgidum + acuminatum) branch) clustered along the chromosomes more than by chance?

Per genome (S022 androgynum, S024 turgidum):
  genes = q1/q2/q3 genes on Chr1-11 (unresolved / missing left out; a gene with segments on two
          chromosomes keeps the segment with more loci), ordered by position on each chromosome.
  neighbour pairs = consecutive genes on the same chromosome, under three definitions:
          adjacent (any distance), adjacent and <= 1 Mb apart, adjacent and <= 2 Mb apart.
  statistics (counts over neighbour pairs):
          same  = both genes in the same class (q1-q1, q2-q2 or q3-q3)
          q1q1, q2q2, q3q3 = both genes in that class
          disc  = both genes discordant (q2 or q3, any combination)
  null  = positions fixed, class labels shuffled --perm times (default 10,000), either
          genome-wide or only within each chromosome (keeps each chromosome's class counts).
  p     = (1 + #null >= observed) / (1 + perm)   one-sided, "more clustered than random"

Output: <out>/clustering_permutation.tsv, <out>/clustering_permutation_<genome>.svg
Usage (conda activate R_env):  python gene_quartet_clustering.py [--perm 10000] [--seed 1]
"""
import argparse
import csv
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import treeutil as T
from gene_quartet_karyotype import COLORS

GENOMES = [("S022", "androgynum"), ("S024", "turgidum")]
CLS = ["q1", "q2", "q3"]
NEIGH = [("adjacent", None), ("adjacent <=1 Mb", 1e6), ("adjacent <=2 Mb", 2e6)]
STATS = ["same", "q1q1", "q2q2", "q3q3", "disc"]
STAT_LABEL = {"same": "same class (any)", "q1q1": "q1-q1", "q2q2": "q2-q2", "q3q3": "q3-q3",
              "disc": "discordant-discordant (q2/q3)"}


def load(path, sid):
    best = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["genome"] != sid or r["class"] not in CLS or not re.search(r"_Chr\d+$", r["chrom"]):
            continue
        if r["gene"] not in best or int(r["n_loci"]) > int(best[r["gene"]]["n_loci"]):
            best[r["gene"]] = r
    genes = [{"gene": g, "chr": int(re.search(r"Chr(\d+)$", r["chrom"]).group(1)),
              "mid": (int(r["start"]) + int(r["end"])) / 2, "cls": CLS.index(r["class"])}
             for g, r in best.items()]
    genes.sort(key=lambda g: (g["chr"], g["mid"]))
    return genes


def pairs(genes, maxdist):
    i = [k for k in range(len(genes) - 1)
         if genes[k]["chr"] == genes[k + 1]["chr"]
         and (maxdist is None or genes[k + 1]["mid"] - genes[k]["mid"] <= maxdist)]
    return np.array(i, dtype=int), np.array(i, dtype=int) + 1


def stats(lab, a, b):
    """lab: (..., n) class codes -> dict of counts over neighbour pairs (a, b)."""
    x, y = lab[..., a], lab[..., b]
    disc = (x > 0) & (y > 0)
    return {"same": (x == y).sum(-1), "q1q1": ((x == 0) & (y == 0)).sum(-1),
            "q2q2": ((x == 1) & (y == 1)).sum(-1), "q3q3": ((x == 2) & (y == 2)).sum(-1),
            "disc": disc.sum(-1)}


def permute(lab, chrom, n, scheme, rng):
    if scheme == "genome":
        return rng.permuted(np.tile(lab, (n, 1)), axis=1)
    out = np.tile(lab, (n, 1))
    for c in np.unique(chrom):
        idx = np.where(chrom == c)[0]
        out[:, idx] = rng.permuted(out[:, idx], axis=1)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--positions", default="../output/gene_quartet_map/gene_genome_positions.tsv")
    ap.add_argument("--out", default="../output/gene_quartet_map")
    ap.add_argument("--perm", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    rows = []
    for sid, label in GENOMES:
        genes = load(a.positions, sid)
        lab = np.array([g["cls"] for g in genes])
        chrom = np.array([g["chr"] for g in genes])
        counts = {c: int((lab == k).sum()) for k, c in enumerate(CLS)}
        null = {s: permute(lab, chrom, a.perm, s, rng) for s in ("genome", "chromosome")}
        fig, axes = plt.subplots(len(STATS), len(NEIGH), figsize=(10, 2.0 * len(STATS) + 0.8))
        for j, (nname, md) in enumerate(NEIGH):
            pa, pb = pairs(genes, md)
            obs = stats(lab, pa, pb)
            nul = {s: stats(null[s], pa, pb) for s in null}
            for i, st in enumerate(STATS):
                for scheme in ("genome", "chromosome"):
                    d = nul[scheme][st]
                    p = (1 + int((d >= obs[st]).sum())) / (1 + a.perm)
                    rows.append([label, nname, scheme, st, len(pa), int(obs[st]), f"{d.mean():.2f}",
                                 f"{np.percentile(d, 95):.0f}", f"{p:.4f}"])
                d = nul["genome"][st]
                p = (1 + int((d >= obs[st]).sum())) / (1 + a.perm)
                ax = axes[i, j]
                lo, hi = int(d.min()), int(max(d.max(), obs[st]))
                ax.hist(d, bins=np.arange(lo - 0.5, hi + 1.5), color="#c9c9c5", edgecolor="none")
                col = {"q1q1": COLORS["q1"], "q2q2": COLORS["q2"], "q3q3": "#d4a800"}.get(st, T.INK)
                ax.axvline(obs[st], color=col, lw=2)
                ax.set_facecolor("none")
                ax.set_yticks([])
                for s in ("left", "right", "top"):
                    ax.spines[s].set_visible(False)
                ax.tick_params(axis="x", labelsize=7, colors=T.INK2)
                ax.text(0.98, 0.95, f"obs {int(obs[st])}\nrandom {d.mean():.1f}\np = {p:.3f}",
                        transform=ax.transAxes, ha="right", va="top", fontsize=7, color=T.INK)
                if i == 0:
                    ax.set_title(f"{nname}\n({len(pa)} neighbour pairs)", fontsize=8.5, color=T.INK)
                if j == 0:
                    ax.set_ylabel(STAT_LABEL[st], fontsize=8, color=T.INK, rotation=0, ha="right", va="center")
        fig.suptitle(f"Aulacomnium {label} ({sid}): clustering of quartet classes along chromosomes "
                     f"({len(genes)} genes: q1 {counts['q1']}, q2 {counts['q2']}, q3 {counts['q3']})\n"
                     f"grey = {a.perm:,} genome-wide label shuffles (positions fixed); line = observed; "
                     f"p = one-sided (more clustered than random)", x=0.02, ha="left", fontsize=9, color=T.INK)
        fig.subplots_adjust(left=0.2, right=0.98, top=0.88, bottom=0.05, hspace=0.55, wspace=0.12)
        T.save(fig, os.path.join(a.out, f"clustering_permutation_{label}"))
        plt.close(fig)
        print(f"[clustering] {label}: {len(genes)} genes {counts}")

    path = os.path.join(a.out, "clustering_permutation.tsv")
    with open(path, "w") as fh:
        fh.write("genome\tneighbours\tshuffle\tstatistic\tn_pairs\tobserved\tnull_mean\tnull_95pct\tp_one_sided\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"[clustering] wrote {path}")


if __name__ == "__main__":
    main()
