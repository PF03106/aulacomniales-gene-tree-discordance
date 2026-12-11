#!/usr/bin/env python3
"""Genealogical sorting index (gsi; Cummings, Neel & Shaw 2008) of each Aulacomnium species in
every gene tree.

Input : Mesochaete-rooted gene trees made for PhyParts (output/phyparts/genetrees_rooted/*.tre,
        209 genes; IQ-TREE UFBoot as node labels). P087_WF04 and P088_WA03 count as A. palustre.
        L5892 (sex-linked) is reported but left out of the ensemble values.

For a group of n tips in a rooted tree:
  U  = internal nodes on the paths from the group's tips to their most recent common ancestor
  gs = (n - 1) / sum over U of (number of children - 1)        (= 1 when the group is monophyletic;
                                                                 polytomies are handled the same way)
  min_gs = (n - 1) / sum over all internal nodes of (number of children - 1)
  gsi = (gs - min_gs) / (1 - min_gs)                            (0 = maximally mixed, 1 = monophyletic)
A group with fewer than 2 tips in a tree is not scored for that tree.

Ensemble gsi (gsiT) = mean gsi over the genes that score the species.
Permutation test: species labels are shuffled among the Aulacomnium tips of each tree (group sizes
and the Mesochaete root kept), --perm times; p = (1 + #null gsiT >= observed) / (1 + perm).

Each analysis is run on the original gene trees and on trees with branches of UFBoot < 50 collapsed.
Gene informativeness for the comparison: parsimony-informative sites (IQ-TREE .iqtree file) and the
mean UFBoot of the gene tree.

Outputs (in --out): gsi_per_gene.tsv, gsi_summary.tsv, gsi_vs_information.tsv
Usage (conda activate R_env): python gsi.py [--perm 1000]
"""
import argparse
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import treeutil as T  # noqa: E402

TS = "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats"
IQ = "/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/output/meso_aula_probe_flank/iqtree_results"
SPECIES = ["heterostichum", "androgynum", "palustre", "turgidum", "acuminatum"]
EXCLUDE = {"L5892"}


def species(tip):
    sp = T.display_species(tip)
    return sp.split("_", 1)[1] if sp.startswith("Aulacomnium_") else None


def collapse(root, thr):
    """Remove internal edges with UFBoot < thr (their children join the parent)."""
    for n in list(root.traverse("post")):
        if n.is_leaf() or n.parent is None:
            continue
        s = T.support(n.label)
        if s is not None and s < thr:
            p = n.parent
            i = p.children.index(n)
            p.children[i:i + 1] = n.children
            for c in n.children:
                c.parent = p
    return root


class Scorer:
    """Pre-computed structure of one tree for fast gsi of any tip set."""

    def __init__(self, root):
        self.parent, self.nchild, self.depth = {}, {}, {}
        self.leaf = {}
        for n in root.traverse("pre"):
            self.parent[n] = n.parent
            self.depth[n] = 0 if n.parent is None else self.depth[n.parent] + 1
            if n.is_leaf():
                self.leaf[n.name] = n
            else:
                self.nchild[n] = len(n.children)
        self.total = sum(k - 1 for k in self.nchild.values())

    def gsi(self, tips):
        n = len(tips)
        if n < 2:
            return None
        nodes = [self.leaf[t] for t in tips]
        # most recent common ancestor
        m = nodes[0]
        for x in nodes[1:]:
            a, b = m, x
            while self.depth[a] > self.depth[b]:
                a = self.parent[a]
            while self.depth[b] > self.depth[a]:
                b = self.parent[b]
            while a is not b:
                a, b = self.parent[a], self.parent[b]
            m = a
        U = set()
        for x in nodes:
            u = self.parent[x]
            while u is not None:
                U.add(u)
                if u is m:
                    break
                u = self.parent[u]
        gs = (n - 1) / sum(self.nchild[u] - 1 for u in U)
        mn = (n - 1) / self.total
        return 1.0 if mn >= 1 else (gs - mn) / (1 - mn)


def informativeness(gene, root):
    pis = None
    f = os.path.join(IQ, f"{gene}_supercontig_trim.iqtree")
    if os.path.exists(f):
        m = re.search(r"Number of parsimony informative sites:\s*(\d+)", open(f).read())
        pis = int(m.group(1)) if m else None
    sup = [T.support(n.label) for n in root.traverse() if not n.is_leaf() and n.parent is not None]
    sup = [s for s in sup if s is not None]
    return pis, (np.mean(sup) if sup else None)


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return np.corrcoef(rx, ry)[0, 1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trees", default=f"{TS}/output/phyparts/genetrees_rooted")
    ap.add_argument("--out", default=f"{TS}/output/gsi")
    ap.add_argument("--perm", type=int, default=1000)
    ap.add_argument("--thresholds", type=float, nargs="+", default=[0, 50])
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)

    files = sorted(glob.glob(os.path.join(a.trees, "*.tre")))
    per_gene, summary, info_rows = [], [], []
    for thr in a.thresholds:
        scored = {sp: [] for sp in SPECIES}          # gsi values of the included genes
        trees = []                                   # (scorer, ingroup tips, labels) for permutations
        for f in files:
            gene = os.path.basename(f)[:-4]
            root = T.read_trees(f)[0]
            if thr == a.thresholds[0]:
                pis, msup = informativeness(gene, root)
            root = collapse(root, thr) if thr > 0 else root
            sc = Scorer(root)
            tips = [t for t in sc.leaf if species(t)]
            labels = [species(t) for t in tips]
            row = [gene, thr, "no" if gene in EXCLUDE else "yes"]
            for sp in SPECIES:
                grp = [t for t, l in zip(tips, labels) if l == sp]
                g = sc.gsi(grp)
                row += [len(grp), "NA" if g is None else f"{g:.4f}"]
                if g is not None and gene not in EXCLUDE:
                    scored[sp].append(g)
            per_gene.append(row)
            if gene not in EXCLUDE:
                trees.append((sc, tips, np.array(labels)))
                if thr == a.thresholds[0]:
                    info_rows.append([gene, pis, msup] + [row[4 + 2 * i] for i in range(len(SPECIES))])

        # permutation null for the ensemble gsi
        null = {sp: np.zeros(a.perm) for sp in SPECIES}
        for k in range(a.perm):
            sums = {sp: [] for sp in SPECIES}
            for sc, tips, labels in trees:
                perm = rng.permutation(labels)
                for sp in SPECIES:
                    g = sc.gsi([t for t, l in zip(tips, perm) if l == sp])
                    if g is not None:
                        sums[sp].append(g)
            for sp in SPECIES:
                null[sp][k] = np.mean(sums[sp])
        for sp in SPECIES:
            v = np.array(scored[sp])
            obs = v.mean()
            p = (1 + np.sum(null[sp] >= obs)) / (1 + a.perm)
            summary.append([sp, thr, len(v), obs, null[sp].mean(), p, np.mean(v == 1.0), np.median(v)])
        print(f"UFBoot < {thr:g} collapsed: " + ", ".join(f"{s[0]} {s[3]:.3f}" for s in summary[-len(SPECIES):]))

    with open(os.path.join(a.out, "gsi_per_gene.tsv"), "w") as fh:
        fh.write("gene\tcollapse_below\tin_ensemble\t" +
                 "\t".join(f"n_{s}\tgsi_{s}" for s in SPECIES) + "\n")
        for r in per_gene:
            fh.write("\t".join(f"{v:g}" if isinstance(v, float) else str(v) for v in r) + "\n")
    with open(os.path.join(a.out, "gsi_summary.tsv"), "w") as fh:
        fh.write("species\tcollapse_below\tn_genes\tensemble_gsi\tnull_mean\tp_perm\tshare_monophyletic\tmedian_gsi\n")
        for r in summary:
            fh.write("\t".join(f"{v:.4g}" if isinstance(v, float) else str(v) for v in r) + "\n")

    # gsi vs gene informativeness (uncollapsed trees)
    with open(os.path.join(a.out, "gsi_vs_information.tsv"), "w") as fh:
        fh.write("species\tmeasure\tn_genes\tspearman_rho\n")
        for i, sp in enumerate(SPECIES):
            for j, name in ((1, "parsimony_informative_sites"), (2, "mean_UFBoot")):
                pts = [(r[j], float(r[3 + i])) for r in info_rows if r[j] is not None and r[3 + i] != "NA"]
                if len(pts) > 5:
                    x, y = np.array(pts).T
                    fh.write(f"{sp}\t{name}\t{len(pts)}\t{spearman(x, y):.3f}\n")
    with open(os.path.join(a.out, "gene_information.tsv"), "w") as fh:
        fh.write("gene\tparsimony_informative_sites\tmean_UFBoot\n")
        for r in info_rows:
            fh.write(f"{r[0]}\t{r[1]}\t{'' if r[2] is None else f'{r[2]:.1f}'}\n")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
