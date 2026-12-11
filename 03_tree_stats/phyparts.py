#!/usr/bin/env python3
"""PhyParts-style gene-tree concordance/conflict analysis + pie-chart cladograms.

For each species tree (concat, astral) and each gene-tree support cutoff (UFBoot), every
gene tree is rooted on Mesochaete and classified at every ingroup node of the species tree:

  concordant     the gene tree has a clade (support >= cutoff) equal to the node's clade
                 (restricted to the taxa present in that gene)
  conflict       the gene tree has a clade (support >= cutoff) that overlaps the node's clade
                 without being nested in it or containing it
                 -> split into "top alternative" (most frequent conflicting clade) and "other"
  uninformative  taxa present, but neither of the above (unresolved / low support)
  missing        < 2 taxa of the clade present; or no non-outgroup taxon outside the clade
                 (resolved only by rooting; PhyParts counts it as concordant -> n_trivial);
                 or the gene clade also matches a nested node because taxa are missing
                 (PhyParts credits only the shallowest node -> n_ambiguous)

This follows PhyParts (Smith et al. 2015, -a 1) definitions. If the PhyParts jar is
available (--jar), it is run on the same rooted trees and its concordant/conflict counts
are compared with these in <prefix>.jar_check.tsv.

Gene trees that cannot be rooted (no Mesochaete, or Mesochaete not monophyletic) are
excluded; see rooting_log.tsv.

Outputs (in --out, default tree_stats/output/phyparts):
  species_<tree>.rooted.tre, genetrees_rooted/*.tre, rooting_log.tsv
  <tree>_bs<cut>.nodes.tsv     one row per species-tree node (counts + top alternative)
  <tree>_bs<cut>.alts.tsv      all conflicting clades per node with gene counts
  <tree>_bs<cut>.genes.tsv     gene x node classification (long format)
  <tree>_bs<cut>.pies.pdf/png  cladogram with pie charts
"""
import argparse
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import treeutil as T  # noqa: E402

CATS = ["concordant", "top_alt", "other_conflict", "uninformative", "missing"]
PIE_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#a9a8a2", "#e6e5e0"]
PIE_LABELS = ["Concordant", "Top alternative", "Other conflict",
              "Uninformative (low support / unresolved)", "Missing taxa"]


def node_id_map(root):
    """Stable node IDs: N1, N2, ... in pre-order of the ladderized rooted species tree."""
    ids, k = {}, 0
    for n in root.traverse():
        if not n.is_leaf():
            k += 1
            ids[n] = f"N{k}"
    return ids


def short(tips):
    """Compact clade label: sample IDs (genome tips get their species epithet)."""
    out = []
    for t in tips:
        sample, sp = T.parse_tip(t)
        out.append(f"{sp.split('_')[-1]}_genome" if sample == "genome" else sample)
    return ",".join(sorted(out))


def prepare_gene_trees(gene_dir, outdir):
    """Root every gene tree on Mesochaete; write one rooted tree per file."""
    gdir = os.path.join(outdir, "genetrees_rooted")
    if os.path.isdir(gdir):
        shutil.rmtree(gdir)
    os.makedirs(gdir)
    genes, log = {}, []
    files = sorted(f for f in os.listdir(gene_dir) if f.endswith(".treefile"))
    for f in files:
        gene = f.replace("_supercontig_trim.treefile", "").replace(".treefile", "")
        t = T.read_trees(os.path.join(gene_dir, f))[0]
        og = T.outgroup_of(t)
        r = T.root_on(t, og) if og else None
        status = "rooted" if r is not None else ("no_outgroup" if not og else "outgroup_not_monophyletic")
        log.append((gene, len(t.leaf_names()), len(og), status))
        if r is None:
            continue
        genes[gene] = r
        with open(os.path.join(gdir, f"{gene}.tre"), "w") as fh:
            fh.write(T.write_newick(r, lengths=True, labels=True) + "\n")
    with open(os.path.join(outdir, "rooting_log.tsv"), "w") as fh:
        fh.write("gene\tn_tips\tn_outgroup_tips\tstatus\n")
        for row in log:
            fh.write("\t".join(map(str, row)) + "\n")
    c = Counter(r[3] for r in log)
    print(f"[phyparts] gene trees: {len(files)} read, {c['rooted']} rooted, "
          f"{c['no_outgroup']} without Mesochaete, {c['outgroup_not_monophyletic']} with non-monophyletic Mesochaete")
    return genes, gdir


def gene_clades(g, cutoff):
    """Clades of a rooted gene tree with >= 2 tips and support >= cutoff (root excluded,
    root children included, as in PhyParts)."""
    cs = T.clade_sets(g)
    out = []
    for n, c in cs.items():
        if n.is_leaf() or n.parent is None or len(c) < 2:
            continue
        if cutoff > 0:
            s = T.support(n.label)
            if s is None or s < cutoff:
                continue
        out.append(c)
    return out, cs[g]


def analyse(species, genes, cutoff, og_all):
    """Classify every gene at every evaluable node. Returns (targets, counts, alts, alt genes, rows).

    Concordance follows PhyParts: a gene clade C is concordant with a species node whose
    clade S satisfies C = S restricted to the gene's taxa; if several nested nodes satisfy
    this (because taxa are missing from the gene), only the shallowest (smallest) one is
    credited. The others are counted as missing (column n_ambiguous)."""
    cs = T.clade_sets(species)
    # candidate nodes = every internal node except the root (as in PhyParts)
    cands = [n for n in species.traverse() if not n.is_leaf() and n.parent is not None]
    targets = [n for n in cands if n.parent.parent is not None]     # reported (root children are trivial)
    res = {n: Counter() for n in targets}
    alts = {n: Counter() for n in targets}
    alt_genes = {n: defaultdict(set) for n in targets}
    rows = []
    for gene, g in genes.items():
        gclades, gtips = gene_clades(g, cutoff)
        # PhyParts concordance: each gene clade -> its shallowest matching species node
        credited, matched = set(), set()
        for C in gclades:
            hits = [n for n in cands if C <= cs[n] and not ((gtips - C) & cs[n])]
            if hits:
                credited.add(min(hits, key=lambda n: len(cs[n])))
                matched.update(hits)
        for n in targets:
            S = cs[n]
            S_g = S & gtips
            outside_in = (gtips - S) - og_all            # ingroup taxa outside the clade
            if len(S_g) < 2:
                cat = "missing"
            elif n in credited:
                if outside_in:
                    cat = "concordant"
                else:                                     # resolved only by rooting
                    cat = "missing"
                    res[n]["trivial"] += 1                # PhyParts counts this as concordant
            else:
                conf = [C for C in gclades if (C & S_g) and (C - S) and (S_g - C)]
                if conf:
                    cat = "conflict"
                    for C in set(conf):
                        alts[n][C] += 1
                        alt_genes[n][C].add(gene)
                elif n in matched:
                    cat = "missing"                       # same clade credited to a nested node
                    res[n]["ambiguous"] += 1
                elif not outside_in:
                    cat = "missing"
                else:
                    cat = "uninformative"
            res[n][cat] += 1
            rows.append((gene, n, cat))
    return targets, res, alts, alt_genes, rows


def run_jar(jar, gdir, species_file, prefix, cutoff, java):
    cmd = [java, "-jar", jar, "-a", "1", "-v", "-d", gdir, "-m", species_file, "-o", prefix]
    if cutoff > 0:
        cmd += ["-s", repr(cutoff - 1e-6)]        # PhyParts keeps support > s; we use >= cutoff
    print("[phyparts] running jar:", " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True)
    with open(prefix + ".jar.log", "w") as fh:
        fh.write(r.stdout + "\n" + r.stderr)
    if r.returncode != 0:
        print(f"[phyparts] WARNING: jar failed (see {prefix}.jar.log)")
        return None
    path = prefix + ".concon.tre"
    if not os.path.exists(path):
        print(f"[phyparts] WARNING: {path} not found")
        return None
    trees = T.read_trees(path)
    out = []
    for t in trees[:2]:                      # tree 1: concordant counts, tree 2: conflict counts
        out.append({c: n.label for n, c in T.clade_sets(t).items() if not n.is_leaf()})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trees", nargs="+", default=list(T.SPECIES_TREES), choices=list(T.SPECIES_TREES))
    ap.add_argument("--cutoffs", nargs="+", type=float, default=[0, 50, 95],
                    help="UFBoot cutoffs for gene-tree clades (0 = use all clades)")
    ap.add_argument("--gene-dir", default=T.GENE_TREE_DIR)
    ap.add_argument("--out", default=os.path.join(T.OUT_DIR, "phyparts"))
    ap.add_argument("--jar", default=os.path.join(T.BASE, "tree_stats/bin/phyparts/target/"
                                                  "phyparts-0.0.1-SNAPSHOT-jar-with-dependencies.jar"),
                    help="PhyParts jar for an optional cross-check (skipped if absent)")
    ap.add_argument("--java", default="java")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    genes, gdir = prepare_gene_trees(a.gene_dir, a.out)
    jar_ok = os.path.exists(a.jar) and shutil.which(a.java)
    if not jar_ok:
        print(f"[phyparts] PhyParts jar not found ({a.jar}) or no java -> skipping jar cross-check")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    for tname in a.trees:
        st = T.read_trees(T.SPECIES_TREES[tname])[0]
        og_all = frozenset(T.outgroup_of(st))
        sp = T.ladderize(T.root_on(st, og_all))
        sp_file = os.path.join(a.out, f"species_{tname}.rooted.tre")
        with open(sp_file, "w") as fh:                   # topology only (PhyParts input)
            fh.write(T.write_newick(sp, lengths=False, labels=False) + "\n")
        ids = node_id_map(sp)
        ngenes = len(genes)

        for cut in a.cutoffs:
            tag = f"{tname}_bs{int(cut)}"
            prefix = os.path.join(a.out, tag)
            targets, res, alts, alt_genes, rows = analyse(sp, genes, cut, og_all)
            cs = T.clade_sets(sp)

            pies, text = {}, {}
            with open(prefix + ".nodes.tsv", "w") as fh:
                fh.write("node\tn_tips\tn_genes\tn_concordant\tn_top_alt\tn_other_conflict\t"
                         "n_uninformative\tn_missing\tn_trivial\tn_ambiguous\tpct_concordant_of_informative\t"
                         "top_alt_clade\tclade\n")
                for n in targets:
                    r = res[n]
                    top_c, top_n = (alts[n].most_common(1)[0] if alts[n] else (frozenset(), 0))
                    other = r["conflict"] - top_n
                    vals = [r["concordant"], top_n, other, r["uninformative"], r["missing"]]
                    inf = r["concordant"] + r["conflict"]
                    pct = 100.0 * r["concordant"] / inf if inf else float("nan")
                    fh.write(f"{ids[n]}\t{len(cs[n])}\t{ngenes}\t" + "\t".join(map(str, vals)) +
                             f"\t{r['trivial']}\t{r['ambiguous']}\t{pct:.1f}\t{short(top_c)}\t{short(cs[n])}\n")
                    pies[n] = vals
                    text[n] = f"{ids[n]}  {r['concordant']}/{r['conflict']}"
            with open(prefix + ".alts.tsv", "w") as fh:
                fh.write("node\trank\tn_genes\talt_clade\tgenes\n")
                for n in targets:
                    for k, (C, cnt) in enumerate(alts[n].most_common(), 1):
                        fh.write(f"{ids[n]}\t{k}\t{cnt}\t{short(C)}\t{','.join(sorted(alt_genes[n][C]))}\n")
            with open(prefix + ".genes.tsv", "w") as fh:
                fh.write("gene\tnode\tcategory\n")
                for gene, n, cat in rows:
                    fh.write(f"{gene}\t{ids[n]}\t{cat}\n")

            # --- optional PhyParts jar cross-check --------------------------------------
            if jar_ok:
                jar = run_jar(a.jar, gdir, sp_file, os.path.join(a.out, "jar_" + tag), cut, a.java)
                if jar:
                    with open(prefix + ".jar_check.tsv", "w") as fh:
                        fh.write("node\tconcord_here_plus_trivial\tconcord_jar\tconflict_here\tconflict_jar\tmatch\n")
                        for n in targets:
                            c_here = res[n]["concordant"] + res[n]["trivial"]   # PhyParts definition
                            f_here = res[n]["conflict"]
                            c_jar = jar[0].get(cs[n])
                            f_jar = jar[1].get(cs[n])
                            ok = (str(c_jar) not in ("None",) and float(c_jar) == c_here
                                  and f_jar is not None and float(f_jar) == f_here)
                            fh.write(f"{ids[n]}\t{c_here}\t{c_jar}\t{f_here}\t{f_jar}\t{ok}\n")
                    print(f"[phyparts] jar cross-check written: {prefix}.jar_check.tsv")

            # --- figure -------------------------------------------------------------------
            fig, ax = plt.subplots(figsize=(8.5, 9))
            fig.patch.set_facecolor(T.SURFACE)
            cut_txt = "all gene-tree clades" if cut == 0 else f"gene-tree clades with UFBoot ≥ {int(cut)}"
            T.draw_cladogram(ax, sp, node_text=text, node_pies=pies, pie_colors=PIE_COLORS,
                             pie_size=16,
                             title=f"PhyParts: {tname} species tree, {len(genes)} rooted gene trees, {cut_txt}",
                             subtitle="Node text: ID  concordant/conflicting gene trees.  " + T.MISLABEL_NOTE)
            handles = [Patch(facecolor=c, edgecolor="#d0cfca", label=l) for c, l in zip(PIE_COLORS, PIE_LABELS)]
            T.bottom_legends(fig, ax, [("Gene trees at node", handles, False),
                                       ("Species", T.species_legend_handles(), True)])
            T.save(fig, f"{prefix}.pies")
            plt.close(fig)
            print(f"[phyparts] {tag}: wrote {prefix}.nodes.tsv / .alts.tsv / .genes.tsv / .pies.pdf")


if __name__ == "__main__":
    main()
