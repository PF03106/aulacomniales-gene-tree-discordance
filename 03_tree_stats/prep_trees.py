#!/usr/bin/env python
"""Step 0: make the rooted input trees shared by PhyParts, gCF/sCF and the cladogram.

Outputs (in output/prep/):
  astral_rooted.tre, concat_rooted.tre   species trees rooted on Mesochaete, topology only
  astral_support.tsv, concat_support.tsv original node labels (ASTRAL LPP; concat SH-aLRT/aBayes/UFBoot) per clade
  genetrees_all.tre + genetrees_all.names   all gene trees, unrooted as IQ-TREE wrote them (for gCF)
  genetrees_rooted.tre + .names             gene trees rooted on Mesochaete (for PhyParts)
  genetrees_rooting.tsv                     per-gene rooting status

Gene trees are kept for PhyParts when Mesochaete is a clade ('clade') or when only one
Mesochaete tip is present ('single'). Trees without Mesochaete ('absent') or with a
non-monophyletic Mesochaete ('nonmono') cannot be rooted consistently and are left out.
"""
import sys

from ete3 import Tree

import common as C

KEEP_STATUS = ("clade", "single")


def check_same(before, after, what):
    if before != after:
        diff = {k for k in before.keys() | after.keys() if before.get(k) != after.get(k)}
        sys.exit(f"ERROR: re-rooting moved labels in {what} ({len(diff)} branches differ)")


def prep_species_trees():
    for name, path in C.SPECIES_TREES.items():
        nwk = C.read_newick_lines(path)[0]
        t = Tree(nwk, format=1)                      # internal labels kept as node names
        # ete3 re-rooting moves `support` along the reversed path but not `name`, so the
        # labels are read per bipartition BEFORE re-rooting and looked up again afterwards.
        labels = C.bipartition_values(t, "name")
        status = C.root_on_outgroup(t)
        if status != "clade":
            sys.exit(f"ERROR: {name} species tree: Mesochaete is not a clade ({status})")
        if set(labels) != set(C.bipartition_values(t, "name")):
            sys.exit(f"ERROR: {name} species tree: re-rooting changed the bipartitions")
        t.ladderize()
        (C.PREP_DIR / f"{name}_rooted.tre").write_text(t.write(format=9) + "\n")

        all_tips = frozenset(t.get_leaf_names())
        with open(C.PREP_DIR / f"{name}_support.tsv", "w") as fh:
            fh.write("clade_key\tlabel\n")
            for node in t.traverse():
                if node.is_leaf() or node.is_root():
                    continue
                key = C.clade_key(node.get_leaf_names(), all_tips)
                # the root's two children share one unrooted edge (no label of its own)
                fh.write(f"{','.join(sorted(key))}\t{labels.get(key, '')}\n")
        print(f"{name}: rooted on Mesochaete, {len(all_tips)} tips")


def prep_gene_trees():
    files = sorted(C.GENE_TREE_DIR.glob("*.treefile"))
    if not files:
        sys.exit(f"ERROR: no *.treefile in {C.GENE_TREE_DIR}")
    all_out, all_names, rooted_out, rooted_names = [], [], [], []
    counts = {}
    with open(C.PREP_DIR / "genetrees_rooting.tsv", "w") as log:
        log.write("gene\tn_tips\tn_outgroup\tstatus\tused_in_phyparts\n")
        for f in files:
            gene = f.name.replace("_supercontig_trim.treefile", "").replace(".treefile", "")
            nwk = C.read_newick_lines(f)[0]
            all_out.append(nwk)
            all_names.append(gene)

            t = Tree(nwk, format=0)                  # internal labels = UFBoot support
            before = C.bipartition_values(t)
            status = C.root_on_outgroup(t)
            keep = status in KEEP_STATUS
            if keep:
                check_same(before, C.bipartition_values(t), gene)
                rooted_out.append(t.write(format=0))
                rooted_names.append(gene)
            counts[status] = counts.get(status, 0) + 1
            n_og = sum(C.is_outgroup(x) for x in t.get_leaf_names())
            log.write(f"{gene}\t{len(t)}\t{n_og}\t{status}\t{'yes' if keep else 'no'}\n")

    (C.PREP_DIR / "genetrees_all.tre").write_text("\n".join(all_out) + "\n")
    (C.PREP_DIR / "genetrees_all.names").write_text("\n".join(all_names) + "\n")
    (C.PREP_DIR / "genetrees_rooted.tre").write_text("\n".join(rooted_out) + "\n")
    (C.PREP_DIR / "genetrees_rooted.names").write_text("\n".join(rooted_names) + "\n")
    print(f"gene trees: {len(files)} read; rooting status {counts}; "
          f"{len(rooted_out)} kept for PhyParts")


if __name__ == "__main__":
    C.PREP_DIR.mkdir(parents=True, exist_ok=True)
    prep_species_trees()
    prep_gene_trees()
