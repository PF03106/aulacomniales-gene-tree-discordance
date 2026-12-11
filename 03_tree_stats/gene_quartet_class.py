#!/usr/bin/env python3
"""Classify every gene tree as q1 / q2 / q3 for ONE species-tree branch, by counting quartets.

Focal branch (default): palustre | (turgidum + acuminatum). Four species groups:
    T = turgidum, A = acuminatum, P = palustre, O = all other species (androgynum,
    heterostichum, Mesochaete)
    q1 = T+A | P+O   (species-tree topology)
    q2 = T+P | A+O
    q3 = A+P | T+O
Mislabelled samples are moved to palustre (treeutil.RELABEL); genome tips count for their species.

For each gene tree (unrooted, no branches collapsed) ALL quartets with one sample from each of
T, A, P, O are enumerated (not one sample per species), and each quartet's topology is read from
topological path lengths: ab|cd when d(a,b) + d(c,d) is the smallest of the three pairings.
f1/f2/f3 = share of resolved quartets with each topology (same idea as ASTRAL's per-gene quartet
support, whose average over genes gives q1/q2/q3).
class = topology with the largest share; "unresolved" on a tie; "missing" if a group is absent.

Output TSV: gene, n_T, n_A, n_P, n_O, n_quartets, f1, f2, f3, class
"""
import argparse
import itertools
import os
from collections import deque

import treeutil as T

GROUPS = {
    "T": {"Aulacomnium_turgidum"},
    "A": {"Aulacomnium_acuminatum"},
    "P": {"Aulacomnium_palustre"},
}
TOPOLOGY = {"q1": "turgidum+acuminatum | palustre+others",
            "q2": "turgidum+palustre | acuminatum+others",
            "q3": "acuminatum+palustre | turgidum+others"}


def group_of(tip):
    sp = T.display_species(tip)
    for g, s in GROUPS.items():
        if sp in s:
            return g
    return "O"


def leaf_distances(root):
    """Topological distance (number of edges) between all leaves of an unrooted tree."""
    adj, leaves = {}, []
    for n in root.traverse():
        adj.setdefault(id(n), [])
        for c in n.children:
            adj[id(n)].append(id(c))
            adj.setdefault(id(c), []).append(id(n))
        if n.is_leaf():
            leaves.append(n)
    dist = {}
    for lf in leaves:
        d = {id(lf): 0}
        q = deque([id(lf)])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in d:
                    d[v] = d[u] + 1
                    q.append(v)
        dist[lf.name] = {o.name: d[id(o)] for o in leaves}
    return dist


def classify(tree):
    groups = {"T": [], "A": [], "P": [], "O": []}
    for x in tree.leaf_names():
        groups[group_of(x)].append(x)
    n = {g: len(v) for g, v in groups.items()}
    if min(n.values()) == 0:
        return n, 0, (None, None, None), "missing"
    D = leaf_distances(tree)
    c = [0, 0, 0]
    for t, a, p, o in itertools.product(groups["T"], groups["A"], groups["P"], groups["O"]):
        s = [D[t][a] + D[p][o],   # q1  TA|PO
             D[t][p] + D[a][o],   # q2  TP|AO
             D[a][p] + D[t][o]]   # q3  AP|TO
        m = min(s)
        if s.count(m) == 1:
            c[s.index(m)] += 1
    tot = sum(c)
    f = tuple(x / tot for x in c) if tot else (0, 0, 0)
    best = max(f)
    cls = "unresolved" if tot == 0 or f.count(best) > 1 else f"q{f.index(best) + 1}"
    return n, tot, f, cls


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gene-dir", default=T.GENE_TREE_DIR)
    ap.add_argument("--out", default="../output/gene_quartet_map/gene_quartet_class.tsv")
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    rows = []
    for f in sorted(os.listdir(a.gene_dir)):
        if not f.endswith(".treefile"):
            continue
        gene = f.replace("_supercontig_trim.treefile", "").replace(".treefile", "")
        tree = T.read_trees(os.path.join(a.gene_dir, f))[0]
        n, tot, fr, cls = classify(tree)
        rows.append([gene, n["T"], n["A"], n["P"], n["O"], tot,
                     *("NA" if x is None else f"{x:.4f}" for x in fr), cls])

    with open(a.out, "w") as fh:
        fh.write("# " + "; ".join(f"{k} = {v}" for k, v in TOPOLOGY.items()) + "\n")
        fh.write("gene\tn_turgidum\tn_acuminatum\tn_palustre\tn_others\tn_quartets\tf1\tf2\tf3\tclass\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    counts = {}
    for r in rows:
        counts[r[-1]] = counts.get(r[-1], 0) + 1
    print(f"[quartet_class] {len(rows)} genes -> {a.out}")
    for k in ("q1", "q2", "q3", "unresolved", "missing"):
        print(f"  {k:10s} {counts.get(k, 0)}")
    ok = [r for r in rows if r[-1] != "missing"]
    if ok:
        print("  mean f1/f2/f3 over genes with all groups: " +
              " / ".join(f"{sum(float(r[6 + i]) for r in ok) / len(ok):.3f}" for i in range(3)))


if __name__ == "__main__":
    main()
