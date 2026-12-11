#!/usr/bin/env python3
"""Collapse gene-tree branches with UFBoot support below a threshold (ete3; run in ete_env).
Usage: python collapse_gene_trees.py in.tre out.tre THRESHOLD"""
import sys
from ete3 import Tree
src, dst, thr = sys.argv[1], sys.argv[2], float(sys.argv[3])
with open(dst, "w") as out:
    for ln in open(src):
        if not ln.strip():
            continue
        t = Tree(ln.strip(), format=0)
        for n in t.traverse("postorder"):
            if not n.is_leaf() and not n.is_root() and n.support < thr:
                n.delete(preserve_branch_length=True)
        out.write(t.write(format=0) + "\n")
