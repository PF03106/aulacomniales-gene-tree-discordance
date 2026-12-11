#!/usr/bin/env python
"""
Re-score candidate networks with the FULL likelihood (CalGTProb -o), using
ONE randomly chosen allele per species in every gene tree.

Why one allele per species: with all alleles (up to 25 tips per gene tree)
CalGTProb -o did not finish even for the species tree in 20 min. With one
allele per species (6 tips) it is fast. Because the choice of allele matters,
the subsampling is repeated (--nrep) with different random seeds and the
conclusions are taken across replicates.

Every candidate network is optimized (branch lengths + gamma, CalGTProb -o)
on exactly the same subsampled gene trees, so their likelihoods are directly
comparable (AIC/BIC in rescore_summary.py).

Input : <analysis>/genetrees/taxon_map.txt, <analysis>/genetrees/<set>/genetrees.tre
        <analysis>/rescore/candidates.tsv  (collect_candidates.py)
Output: <analysis>/rescore/<set>/sub<k>.nex     NEXUS: trees + candidate networks + CalGTProb -o
        <analysis>/rescore/<set>/sub<k>.tre     the subsampled gene trees (for checking)
        <analysis>/rescore/jobs_rescore.tsv     manifest for run_rescore.sh
          columns: task_id set sub seed n_trees nexus output

Gene trees left with < 3 species after subsampling carry no topology
information and are dropped (counted in the manifest).

Usage:
  ~/miniconda3/envs/uvfinder/bin/python -I rescore_prep.py \
      --analysis-dir output/aula_mesochaete --sets bs0 bs50 bs95 --nrep 10
"""

import argparse
import os
import random
import sys

from ete3 import Tree


def read_map(path):
    body = open(path).read().strip().lstrip("<").rstrip(">")
    tip2sp = {}
    for block in body.split(";"):
        sp, members = block.split(":")
        for m in members.split(","):
            tip2sp[m.strip()] = sp.strip()
    return tip2sp


def read_candidates(path):
    cands = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            cands.append((row["name"], row["newick"]))
    return cands


def subsample(newick, tip2sp, rng):
    """Keep one random tip per species, rename it to the species name.
    The root position of the input (rooted) tree is kept."""
    t = Tree(newick, format=9)
    by_sp = {}
    for leaf in t.iter_leaves():
        by_sp.setdefault(tip2sp[leaf.name], []).append(leaf)
    if len(by_sp) < 3:
        return None
    keep = []
    for sp in sorted(by_sp):                       # sorted -> reproducible with the seed
        leaf = rng.choice(sorted(by_sp[sp], key=lambda x: x.name))
        leaf.name = sp
        keep.append(leaf)
    t.prune(keep)
    while len(t.children) == 1:                    # drop a unary root left by pruning
        t = t.children[0]
        t.up = None
    return t.write(format=9)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--analysis-dir", required=True)
    ap.add_argument("--sets", nargs="+", default=["bs0", "bs50", "bs95"])
    ap.add_argument("--nrep", type=int, default=10, help="number of allele subsamples per set")
    ap.add_argument("--base-seed", type=int, default=20261109)
    args = ap.parse_args()

    analysis = os.path.abspath(args.analysis_dir)
    gdir = os.path.join(analysis, "genetrees")
    rdir = os.path.join(analysis, "rescore")
    cand_file = os.path.join(rdir, "candidates.tsv")
    if not os.path.exists(cand_file):
        sys.exit(f"{cand_file} not found - run collect_candidates.py first")

    tip2sp = read_map(os.path.join(gdir, "taxon_map.txt"))
    cands = read_candidates(cand_file)
    print(f"{len(cands)} candidate networks: {' '.join(n for n, _ in cands)}")

    rows = []
    task = 0
    for si, s in enumerate(args.sets):
        trees = [l.strip() for l in open(os.path.join(gdir, s, "genetrees.tre")) if l.strip()]
        os.makedirs(os.path.join(rdir, s), exist_ok=True)
        for k in range(1, args.nrep + 1):
            task += 1
            seed = args.base_seed + si * 1000 + k
            rng = random.Random(seed)
            sub = [x for x in (subsample(nw, tip2sp, rng) for nw in trees) if x]
            tag = f"sub{k:02d}"
            with open(os.path.join(rdir, s, f"{tag}.tre"), "w") as fh:
                fh.write("\n".join(sub) + "\n")

            lines = ["#NEXUS", "", "BEGIN NETWORKS;"]
            lines += [f"Network {name} = {nw}" for name, nw in cands]
            lines += ["END;", "", "BEGIN TREES;"]
            lines += [f"Tree g{i} = {nw}" for i, nw in enumerate(sub, 1)]
            lines += ["END;", "", "BEGIN PHYLONET;"]
            # gene-tree tips are already species names -> no -a needed
            lines += [f"CalGTProb {name} (all) -o;" for name, _ in cands]
            lines += ["END;", ""]
            nex = os.path.join(rdir, s, f"{tag}.nex")
            with open(nex, "w") as fh:
                fh.write("\n".join(lines))
            out = os.path.join(rdir, s, f"{tag}.out")
            rows.append(f"{task}\t{s}\t{k}\t{seed}\t{len(sub)}\t{nex}\t{out}\n")
            if k == 1:
                print(f"[{s}] {len(sub)}/{len(trees)} gene trees with >= 3 species after subsampling")

    man = os.path.join(rdir, "jobs_rescore.tsv")
    with open(man, "w") as fh:
        fh.write("task_id\tset\tsub\tseed\tn_trees\tnexus\toutput\n" + "".join(rows))
    print(f"{len(rows)} jobs -> {man}  (sbatch --array=1-{len(rows)})")


if __name__ == "__main__":
    main()
