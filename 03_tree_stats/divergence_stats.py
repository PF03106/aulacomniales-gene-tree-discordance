#!/usr/bin/env python3
"""Nucleotide diversity (pi), absolute divergence (Dxy), net divergence (Da) and Hudson's Fst
for the five Aulacomnium species, pooled over genes and per gene.

Same input and site rules as within_species_pi.py, so pi matches pi_table.tsv:
  - concatenated supermatrix + partition file of meso_aula_probe_flank (one partition = one gene)
  - a pair of samples is compared only at sites where both have A/C/G/T (pairwise deletion)
  - P087_WF04 and P088_WA03 are counted as A. palustre
  - L5892 (sex-linked) is left out of all pooled values; per-gene values are still reported for it

Definitions (all pooled as sum of differences / sum of compared sites over the pairs):
  pi_X  = mean p-distance between two samples of species X
  Dxy   = mean p-distance between a sample of X and a sample of Y
  Da    = Dxy - (pi_X + pi_Y) / 2
  Fst   = 1 - ((pi_X + pi_Y) / 2) / Dxy = Da / Dxy        (Hudson et al. 1992; ratio of averages,
                                                          Bhatia et al. 2013)
95% CI: bootstrap over genes (--boot replicates).

Outputs (in --out):
  species_pi.tsv          pi per species (with / without genome assemblies)
  pairwise_divergence.tsv Dxy, Da, Fst for every species pair (with / without genome assemblies)
  node_divergence.tsv     the same for the two groups split at each node of the species tree
  per_gene.tsv            pi per species and Dxy, Da, Fst per species pair, for every gene
Usage (conda activate R_env): python divergence_stats.py [--boot 1000]
"""
import argparse
import itertools
import os
import re

import numpy as np

D = "/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/output/meso_aula_probe_flank/species_tree_concat"
FASTA = f"{D}/meso_aula_probe_flank_supermatrix.fasta"
PART = f"{D}/meso_aula_probe_flank_partition.txt"
RELABEL = {"P087_WF04": "palustre", "P088_WA03": "palustre"}
SPECIES = ["heterostichum", "androgynum", "palustre", "turgidum", "acuminatum"]
# species tree (ASTRAL and concatenation agree): (het, (and, (pal, (tur, acu))))
NODES = [("turgidum+acuminatum", ["turgidum"], ["acuminatum"]),
         ("PAT", ["palustre"], ["turgidum", "acuminatum"]),
         ("androgynum+PAT", ["androgynum"], ["palustre", "turgidum", "acuminatum"]),
         ("Aulacomnium", ["heterostichum"], ["androgynum", "palustre", "turgidum", "acuminatum"])]


def read_fasta(path):
    seqs, name = {}, None
    for ln in open(path):
        ln = ln.strip()
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(ln)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def species_of(name):
    for tag, sp in RELABEL.items():
        if tag in name:
            return sp
    m = re.search(r"Aulacomnium_([a-z]+)", name)
    return m.group(1) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/divergence")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--exclude", nargs="*", default=["L5892"], help="genes left out of pooled values")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    seqs = read_fasta(FASTA)
    names = [n for n in seqs if species_of(n) in SPECIES]
    sp = [species_of(n) for n in names]
    code = np.full(256, -1, dtype=np.int8)
    for i, b in enumerate("ACGT"):
        code[ord(b)] = i
    M = np.stack([code[np.frombuffer(seqs[n].encode(), dtype=np.uint8)] for n in names])

    genes = []
    for ln in open(PART):
        m = re.match(r"\s*\S+,\s*(\S+)\s*=\s*(\d+)-(\d+)", ln)
        if m:
            genes.append((m.group(1), int(m.group(2)) - 1, int(m.group(3))))
    keep = np.array([g not in a.exclude for g, _, _ in genes])
    print(f"{len(genes)} genes; pooled values use {keep.sum()} (excluded: {a.exclude})")

    # differences and compared sites for every pair of samples x gene
    pairs = list(itertools.combinations(range(len(names)), 2))
    diff = np.zeros((len(pairs), len(genes)))
    comp = np.zeros_like(diff)
    for p, (i, j) in enumerate(pairs):
        ok = (M[i] >= 0) & (M[j] >= 0)
        neq = (M[i] != M[j]) & ok
        for g, (_, s, e) in enumerate(genes):
            comp[p, g] = ok[s:e].sum()
            diff[p, g] = neq[s:e].sum()

    def rows_for(x, y, with_genome):
        """Pair indices within species x (y is None) or between x and y."""
        out = []
        for p, (i, j) in enumerate(pairs):
            if not with_genome and ("genome" in names[i] or "genome" in names[j]):
                continue
            if y is None and sp[i] == sp[j] == x:
                out.append(p)
            elif y is not None and {sp[i], sp[j]} == {x, y} and sp[i] != sp[j]:
                out.append(p)
        return out

    rng = np.random.default_rng(a.seed)
    kept_idx = np.flatnonzero(keep)
    boots = rng.choice(kept_idx, size=(a.boot, kept_idx.size), replace=True)
    W = np.stack([np.bincount(b, minlength=len(genes)) for b in boots])   # (boot, genes)
    w_all = keep.astype(float)

    def pooled(rows, w):
        """sum diff / sum comp over the pair rows, with gene weights w (1-D or (boot, genes))."""
        d, c = diff[rows].sum(0), comp[rows].sum(0)
        return (w @ d) / (w @ c)

    def ci(v):
        return np.percentile(v, [2.5, 97.5])

    pi_rows, pair_rows = [], []
    for wg in (True, False):
        label = "with_genome" if wg else "no_genome"
        pis, pis_b = {}, {}
        for x in SPECIES:
            r = rows_for(x, None, wg)
            n = len({i for p in r for i in pairs[p]})
            pis[x], pis_b[x] = pooled(r, w_all), pooled(r, W)
            pi_rows.append([x, label, n, pis[x], *ci(pis_b[x])])
        for x, y in itertools.combinations(SPECIES, 2):
            r = rows_for(x, y, wg)
            dxy, dxy_b = pooled(r, w_all), pooled(r, W)
            mean_pi, mean_pi_b = (pis[x] + pis[y]) / 2, (pis_b[x] + pis_b[y]) / 2
            da, da_b = dxy - mean_pi, dxy_b - mean_pi_b
            fst, fst_b = da / dxy, da_b / dxy_b
            pair_rows.append([x, y, label, dxy, *ci(dxy_b), mean_pi, da, *ci(da_b), fst, *ci(fst_b)])

    # node level: the two groups that split at each node of the species tree
    #   Dxy  = pooled over all sample pairs across the node
    #   pi   = mean of (mean pi of the species in group 1, mean pi of the species in group 2)
    node_rows = []
    pis_all = {x: pooled(rows_for(x, None, True), w_all) for x in SPECIES}
    pis_all_b = {x: pooled(rows_for(x, None, True), W) for x in SPECIES}
    for node, g1, g2 in NODES:
        r = [p for x in g1 for y in g2 for p in rows_for(x, y, True)]
        dxy, dxy_b = pooled(r, w_all), pooled(r, W)
        mp = (np.mean([pis_all[x] for x in g1]) + np.mean([pis_all[x] for x in g2])) / 2
        mp_b = (np.mean([pis_all_b[x] for x in g1], 0) + np.mean([pis_all_b[x] for x in g2], 0)) / 2
        node_rows.append([node, "+".join(g1), "+".join(g2), dxy, *ci(dxy_b), mp, dxy - mp, *ci(dxy_b - mp_b),
                          (dxy - mp) / dxy, *ci((dxy_b - mp_b) / dxy_b)])
    with open(os.path.join(a.out, "node_divergence.tsv"), "w") as fh:
        fh.write("node\tgroup1\tgroup2\tDxy\tDxy_lo95\tDxy_hi95\tmean_pi\tDa\tDa_lo95\tDa_hi95\tFst\tFst_lo95\tFst_hi95\n")
        for r in node_rows:
            fh.write("\t".join(f"{v:.5f}" if isinstance(v, float) else str(v) for v in r) + "\n")

    with open(os.path.join(a.out, "species_pi.tsv"), "w") as fh:
        fh.write("species\tsample_set\tn\tpi\tpi_lo95\tpi_hi95\n")
        for r in pi_rows:
            fh.write("\t".join(f"{v:.5f}" if isinstance(v, float) else str(v) for v in r) + "\n")
    with open(os.path.join(a.out, "pairwise_divergence.tsv"), "w") as fh:
        fh.write("species1\tspecies2\tsample_set\tDxy\tDxy_lo95\tDxy_hi95\tmean_pi\t"
                 "Da\tDa_lo95\tDa_hi95\tFst\tFst_lo95\tFst_hi95\n")
        for r in pair_rows:
            fh.write("\t".join(f"{v:.5f}" if isinstance(v, float) else str(v) for v in r) + "\n")

    # per gene (all samples incl. genome assemblies; NaN when no site was compared)
    with np.errstate(divide="ignore", invalid="ignore"):
        def per_gene(rows):
            d, c = diff[rows].sum(0), comp[rows].sum(0)
            return d / c, c / max(len(rows), 1)
        cols, data = ["gene", "start", "end", "in_pooled"], []
        pi_g = {}
        for x in SPECIES:
            pi_g[x], sites = per_gene(rows_for(x, None, True))
            cols += [f"pi_{x}", f"sites_{x}"]
            data += [pi_g[x], sites]
        for x, y in itertools.combinations(SPECIES, 2):
            dxy, sites = per_gene(rows_for(x, y, True))
            da = dxy - (pi_g[x] + pi_g[y]) / 2
            fst = np.where(dxy > 0, da / dxy, np.nan)
            t = f"{x[:3]}_{y[:3]}"
            cols += [f"Dxy_{t}", f"Da_{t}", f"Fst_{t}", f"sites_{t}"]
            data += [dxy, da, fst, sites]
    with open(os.path.join(a.out, "per_gene.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for g, (name, s, e) in enumerate(genes):
            vals = [name, s + 1, e, "yes" if keep[g] else "no"]
            vals += [("NA" if np.isnan(v[g]) else f"{v[g]:.5f}") for v in data]
            fh.write("\t".join(map(str, vals)) + "\n")
    print(f"wrote species_pi.tsv, pairwise_divergence.tsv, per_gene.tsv in {a.out}")


if __name__ == "__main__":
    main()
