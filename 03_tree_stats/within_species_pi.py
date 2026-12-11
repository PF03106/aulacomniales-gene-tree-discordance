#!/usr/bin/env python3
"""Within-species nucleotide diversity (pi = mean pairwise p-distance) per Aulacomnium species.

Input : the concatenated supermatrix + RAxML-style partition file (meso_aula_probe_flank).
Rules :
  - sites compared per pair only where both samples have A/C/G/T (gaps, N, ?, IUPAC skipped)
  - the sex-linked/paralogous locus L5892 is excluded (--exclude)
  - mislabelled samples P087_WF04 and P088_WA03 are counted as A. palustre
  - pi for a set of samples = sum(differences) / sum(compared sites) over all pairs
Outputs (in --out):
  pi_per_pair.tsv        p-distance for every within-species pair
  pi_summary.tsv         per species x sample set (with / without genome assemblies):
                         n, pi (all samples), pi rarefied to k samples (mean over all k-subsets),
                         95% CI from bootstrapping loci (--boot replicates)
Usage (conda activate R_env): python within_species_pi.py [--k 3] [--boot 1000]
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


def read_fasta(path):
    seqs, name = {}, None
    for ln in open(path):
        ln = ln.strip()
        if ln.startswith(">"):
            name = ln[1:]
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
    ap.add_argument("--out", default="/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/within_species_pi")
    ap.add_argument("--k", type=int, default=3)
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--exclude", nargs="*", default=["L5892"])
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    seqs = read_fasta(FASTA)
    names = [n for n in seqs if species_of(n) in SPECIES]
    code = np.full(256, -1, dtype=np.int8)
    for i, b in enumerate("ACGT"):
        code[ord(b)] = i
    M = np.stack([code[np.frombuffer(seqs[n].encode(), dtype=np.uint8)] for n in names])

    parts = []
    for ln in open(PART):
        m = re.match(r"\s*\S+,\s*(\S+)\s*=\s*(\d+)-(\d+)", ln)
        if m and m.group(1) not in a.exclude:
            parts.append((m.group(1), int(m.group(2)) - 1, int(m.group(3))))
    print(f"{len(parts)} loci used; excluded: {a.exclude}")

    # per-locus differences / compared sites for every within-species pair
    pair_idx = [(i, j) for i, j in itertools.combinations(range(len(names)), 2)
                if species_of(names[i]) == species_of(names[j])]
    diff = np.zeros((len(pair_idx), len(parts)))
    comp = np.zeros_like(diff)
    for p, (i, j) in enumerate(pair_idx):
        x, y = M[i], M[j]
        for l, (_, s, e) in enumerate(parts):
            ok = (x[s:e] >= 0) & (y[s:e] >= 0)
            comp[p, l] = ok.sum()
            diff[p, l] = (x[s:e][ok] != y[s:e][ok]).sum()

    with open(os.path.join(a.out, "pi_per_pair.tsv"), "w") as fh:
        fh.write("species\tsample1\tsample2\tsites_compared\tdifferences\tp_distance\n")
        for p, (i, j) in enumerate(pair_idx):
            c, d = comp[p].sum(), diff[p].sum()
            fh.write(f"{species_of(names[i])}\t{names[i]}\t{names[j]}\t{int(c)}\t{int(d)}\t{d / c:.5f}\n")

    rng = np.random.default_rng(a.seed)
    boots = rng.integers(0, len(parts), size=(a.boot, len(parts)))
    weights = np.stack([np.bincount(b, minlength=len(parts)) for b in boots])  # (boot, loci)

    def pi_of(sample_sets, w=None):
        """mean over sample sets of pooled pi; w = locus weights (None = all once)."""
        vals = []
        for ss in sample_sets:
            rows = [p for p, (i, j) in enumerate(pair_idx) if i in ss and j in ss]
            dsum, csum = diff[rows].sum(0), comp[rows].sum(0)
            if w is None:
                vals.append(dsum.sum() / csum.sum())
            else:
                vals.append((w @ dsum) / (w @ csum))
        return np.mean(vals, axis=0)

    rows_out = []
    for with_genome in (True, False):
        for sp in SPECIES:
            idx = [k for k, n in enumerate(names) if species_of(n) == sp
                   and (with_genome or "genome" not in n)]
            n = len(idx)
            full = [set(idx)]
            subs = [set(c) for c in itertools.combinations(idx, a.k)] if n >= a.k else []
            row = [sp, "with_genome" if with_genome else "no_genome", n,
                   pi_of(full), *np.percentile(pi_of(full, weights), [2.5, 97.5])]
            if subs:
                row += [len(subs), pi_of(subs), *np.percentile(pi_of(subs, weights), [2.5, 97.5])]
            else:
                row += [0, np.nan, np.nan, np.nan]
            rows_out.append(row)

    with open(os.path.join(a.out, "pi_summary.tsv"), "w") as fh:
        fh.write(f"species\tsample_set\tn\tpi_all\tpi_all_lo95\tpi_all_hi95\t"
                 f"n_subsets_k{a.k}\tpi_k{a.k}\tpi_k{a.k}_lo95\tpi_k{a.k}_hi95\n")
        for r in rows_out:
            fh.write("\t".join(f"{v:.5f}" if isinstance(v, float) else str(v) for v in r) + "\n")
    print(open(os.path.join(a.out, "pi_summary.tsv")).read())


if __name__ == "__main__":
    main()
