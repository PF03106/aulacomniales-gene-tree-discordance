#!/usr/bin/env python3
"""Low-divergence genes between PAT species (RND) and their clustering along the chromosomes.

Input: per_gene.tsv from divergence_stats.py (per-gene Dxy for every species pair; L5892 excluded,
genes with fewer than --min-sites compared sites excluded).

1. RND (Feder et al. 2005) for each PAT pair X-Y and gene:
       RND = Dxy(X, Y) / mean(Dxy(X, O), Dxy(Y, O))
   O = outgroup species (default A. androgynum; A. heterostichum as a sensitivity check).
   Dividing by the distance to the outgroup corrects for genes that simply evolve slowly.
   Outlier screen (APPROXIMATE): log(RND) is compared with the bulk of the genes using a robust
   z-score (median and MAD), one-sided for low values; p from the normal distribution, then
   Benjamini-Hochberg FDR. This is not a test against a coalescent null without gene flow
   (that needs simulation, e.g. JML), so flagged genes are candidates only.

2. Permutation test for clustering along the A. turgidum chromosomes (gene positions only; same
   positions as the quartet clustering test). Genes stay at their positions, values are shuffled
   (--perm times, genome-wide or within each chromosome). Statistics:
     lag1_corr      correlation of log(RND) between adjacent genes on the same chromosome
     low_pairs      adjacent pairs with both genes in the lowest 10% of log(RND)
     min_window     lowest running mean of log(RND) over --window neighbouring genes
   p (one-sided, "more clustered / lower than random") = (1 + #null as extreme) / (1 + perm)

Outputs (in --out): rnd_per_gene.tsv, rnd_clustering_permutation.tsv
Usage (conda activate R_env): python rnd_permutation.py [--perm 10000]
"""
import argparse
import csv
import math
import os
import re

import numpy as np

TS = "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats"
POS = f"{TS}/output/gene_quartet_map/gene_genome_positions.tsv"
PAIRS = [("pal", "tur"), ("pal", "acu"), ("tur", "acu")]
ORDER = ["het", "and", "pal", "tur", "acu"]          # column order used in per_gene.tsv


def col(x, y):
    a, b = sorted((x, y), key=ORDER.index)
    return f"{a}_{b}"


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, i in reversed(list(enumerate(o, 1))):
        prev = min(prev, p[i] * n / rank)
        q[i] = prev
    return q


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=f"{TS}/output/divergence")
    ap.add_argument("--outgroups", nargs="+", default=["and", "het"])
    ap.add_argument("--min-sites", type=float, default=300)
    ap.add_argument("--perm", type=int, default=10000)
    ap.add_argument("--window", type=int, default=5)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rows = [r for r in csv.DictReader(open(f"{a.dir}/per_gene.tsv"), delimiter="\t") if r["in_pooled"] == "yes"]

    # gene positions on A. turgidum (S024); a gene on two chromosomes keeps the segment with more loci
    pos = {}
    for r in csv.DictReader(open(POS), delimiter="\t"):
        m = re.search(r"Chr0*(\d+)$", r["chrom"])
        if r["genome"] == "S024" and m and (r["gene"] not in pos or int(r["n_loci"]) > pos[r["gene"]][2]):
            pos[r["gene"]] = (int(m.group(1)), (int(r["start"]) + int(r["end"])) / 2, int(r["n_loci"]))

    out_rows, perm_rows = [], []
    rng = np.random.default_rng(a.seed)
    for og in a.outgroups:
        for x, y in PAIRS:
            genes, rnd, dxy = [], [], []
            for r in rows:
                v, s = r[f"Dxy_{col(x, y)}"], r[f"sites_{col(x, y)}"]
                o1, o2 = r[f"Dxy_{col(x, og)}"], r[f"Dxy_{col(y, og)}"]
                if "NA" in (v, s, o1, o2) or float(s) < a.min_sites:
                    continue
                dout = (float(o1) + float(o2)) / 2
                if dout <= 0 or float(v) <= 0:
                    continue        # log undefined; a Dxy of 0 is listed in the table but not tested
                genes.append(r["gene"])
                rnd.append(float(v) / dout)
                dxy.append(float(v))
            lr = np.log(rnd)
            med = np.median(lr)
            mad = 1.4826 * np.median(np.abs(lr - med))
            z = (lr - med) / mad
            p = np.array([0.5 * math.erfc(-zz / math.sqrt(2)) for zz in z])     # P(Z <= z), low tail
            q = bh(p)
            for g, rv, dv, zz, pp, qq in zip(genes, rnd, dxy, z, p, q):
                out_rows.append([f"{x}-{y}", og, g, dv, rv, zz, pp, qq, "yes" if qq < 0.05 else ""])

            # clustering along chromosomes (genes with a position on Chr1-10)
            pg = sorted(((pos[g][0], pos[g][1], v) for g, v in zip(genes, lr) if g in pos))
            chrom = np.array([c for c, _, _ in pg])
            vals = np.array([v for _, _, v in pg])
            adj = np.flatnonzero(chrom[1:] == chrom[:-1])                  # i and i+1 adjacent
            thr = np.quantile(vals, 0.10)
            win_idx = [np.arange(i, i + a.window) for i in range(len(vals) - a.window + 1)
                       if chrom[i] == chrom[i + a.window - 1]]
            win_idx = np.array(win_idx)

            def stats(v):
                low = v <= thr
                return (np.corrcoef(v[adj], v[adj + 1])[0, 1],
                        int(np.sum(low[adj] & low[adj + 1])),
                        v[win_idx].mean(1).min())

            obs = stats(vals)
            for mode in ("genome", "chromosome"):
                null = np.empty((a.perm, 3))
                for k in range(a.perm):
                    v = vals.copy()
                    if mode == "genome":
                        rng.shuffle(v)
                    else:
                        for c in np.unique(chrom):
                            idx = np.flatnonzero(chrom == c)
                            v[idx] = rng.permutation(v[idx])
                    null[k] = stats(v)
                for j, (name, more_extreme) in enumerate([("lag1_corr", lambda n, o: n >= o),
                                                         ("low_pairs", lambda n, o: n >= o),
                                                         ("min_window", lambda n, o: n <= o)]):
                    pv = (1 + np.sum(more_extreme(null[:, j], obs[j]))) / (1 + a.perm)
                    perm_rows.append([f"{x}-{y}", og, mode, name, len(vals), len(adj), obs[j],
                                      null[:, j].mean(), pv])

    with open(f"{a.dir}/rnd_per_gene.tsv", "w") as fh:
        fh.write("pair\toutgroup\tgene\tDxy\tRND\trobust_z\tp_low_approx\tq_BH\tflag_q05\n")
        for r in sorted(out_rows, key=lambda r: (r[1], r[0], r[6])):
            fh.write("\t".join(f"{v:.5g}" if isinstance(v, float) else str(v) for v in r) + "\n")
    with open(f"{a.dir}/rnd_clustering_permutation.tsv", "w") as fh:
        fh.write("pair\toutgroup\tshuffle\tstatistic\tn_genes\tn_adjacent_pairs\tobserved\tnull_mean\tp_one_sided\n")
        for r in perm_rows:
            fh.write("\t".join(f"{v:.4g}" if isinstance(v, float) else str(v) for v in r) + "\n")
    print("wrote rnd_per_gene.tsv and rnd_clustering_permutation.tsv in", a.dir)


if __name__ == "__main__":
    main()
