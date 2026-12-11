#!/usr/bin/env python3
"""ASTRAL quartet-support pie charts on the (Mesochaete-rooted) ASTRAL species tree.

wASTRAL (ASTER 1.22, needs `module load aster/1.22`) scores the fixed ASTRAL tree
(-C -c, -u 2) and reports for every internal branch the quartet frequencies of the three
possible topologies around it:
   q1 = species-tree topology, q2 / q3 = the two alternatives
Checked against direct quartet counting (unweighted mode): with L, R = the two child
clades of a node as written by ASTRAL, S = its sibling clade and O = the rest,
q1 = LR|SO, q2 = LS|RO, q3 = LO|RS. Here each alternative is translated to the
Mesochaete-rooted tree and written as "X + Y" (the two groups it puts together).

Modes:
  unweighted : --mode 4, plain quartet frequencies (main figure; q2 vs q3 interpretable)
  hybrid     : --mode 1, the weighting used to infer the ASTRAL tree (support + length)

Under ILS alone the two alternatives are expected at equal frequency (q2 = q3). The
column p_q2_vs_q3 is a simple chi-square test (1 df) of f2 = f3 on the effective numbers
of gene trees (unweighted mode only); treat it as exploratory.

Outputs (in --out, default tree_stats/output/astral_quartets):
  astral_<mode>.scored.tre           wASTRAL output with full annotations
  astral_<mode>.quartets.tsv         node ID (same numbering as other analyses), clade,
                                     pp1, q1-q3, f1-f3, alternative groupings, test
  astral_<mode>.quartet_pies.svg     cladogram with q1/q2/q3 pies
"""
import argparse
import math
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import treeutil as T  # noqa: E402

PIE_COLORS = ["#2a78d6", "#eb6834", "#1baf7a"]
MODES = {"unweighted": "4", "hybrid": "1"}


def run_wastral(mode, out, threads):
    dst = os.path.join(out, f"astral_{mode}.scored.tre")
    cmd = ["wastral", "-C", "-c", T.SPECIES_TREES["astral"], "--mode", MODES[mode], "-u", "2",
           "-t", str(threads), "-o", dst, T.GENE_TREES]
    print("[astral_quartets] " + " ".join(cmd))
    with open(dst.replace(".tre", ".log"), "w") as log:
        subprocess.run(cmd, check=True, stderr=log)
    return dst


def read_annotated(path):
    """Parse the wASTRAL -u 2 tree; annotations become node attributes via a lookup."""
    txt = open(path).read()
    ann = []

    def keep(m):
        ann.append(dict(kv.split("=", 1) for kv in m.group(1).split(";") if "=" in kv))
        return f"A{len(ann) - 1}"
    t = T.parse_newick(re.sub(r"'\[([^\]]*)\]'", keep, txt))
    return t, ann


def group_name(tips, all_tips):
    """Readable name for a set of tips."""
    sp = {T.display_species(t) for t in tips}
    if len(sp) == 1:
        s = next(iter(sp))
        whole = {t for t in all_tips if T.display_species(t) == s}
        if set(tips) == whole:
            return s.split("_")[-1]
        if len(tips) > 3:
            return f"{s.split('_')[-1]} ({len(tips)} samples)"
    if len(tips) <= 3:
        return ",".join(sorted(T.display_label(t)[1] if T.parse_tip(t)[0] != "genome"
                               else T.display_species(t).split("_")[-1] + "_genome" for t in tips))
    return "+".join(sorted(x.split("_")[-1] for x in sp))


def chi2_1df_p(a, b):
    if a + b <= 0:
        return float("nan")
    x = (a - b) ** 2 / (a + b)
    return math.erfc(math.sqrt(x / 2.0))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(T.OUT_DIR, "astral_quartets"))
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 2)))
    ap.add_argument("--modes", nargs="+", default=list(MODES), choices=list(MODES))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    for mode in a.modes:
        native, ann = read_annotated(run_wastral(mode, a.out, a.threads))
        tips = frozenset(native.leaf_names())
        ncs = T.clade_sets(native)

        # quadripartition + q values per branch, keyed by the bipartition
        by_split = {}
        for n in native.traverse():
            if n.is_leaf() or n.parent is None or not (n.label or "").startswith("A") or len(n.children) != 2:
                continue
            d = ann[int(n.label[1:])]
            L, R = ncs[n.children[0]], ncs[n.children[1]]
            S = ncs[next(c for c in n.parent.children if c is not n)]
            O = tips - L - R - S
            by_split[frozenset([ncs[n], tips - ncs[n]])] = (d, {"L": L, "R": R, "S": S, "O": O})

        og = frozenset(T.outgroup_of(native))
        rooted = T.ladderize(T.root_on(native, og))
        rcs = T.clade_sets(rooted)
        nid, k = {}, 0
        for n in rooted.traverse():
            if not n.is_leaf():
                k += 1
                nid[n] = f"N{k}"

        pies, text, rows = {}, {}, []
        for n in rooted.traverse():
            if n.is_leaf() or n.parent is None:
                continue
            if n.parent.parent is None and (rcs[n] & og):
                continue                      # same branch as the ingroup node; shown there
            hit = by_split.get(frozenset([rcs[n], tips - rcs[n]]))
            if hit is None:
                continue
            d, g = hit
            q = [float(d.get(x, "nan")) for x in ("q1", "q2", "q3")]
            f = [float(d.get(x, "nan")) for x in ("f1", "f2", "f3")]
            nm = {key: group_name(v, tips) for key, v in g.items()}
            alt1 = f"{nm['L']} + {nm['S']}  |  {nm['R']} + {nm['O']}"
            alt2 = f"{nm['L']} + {nm['O']}  |  {nm['R']} + {nm['S']}"
            p = chi2_1df_p(f[1], f[2]) if mode == "unweighted" else float("nan")
            pies[n] = q
            flag = "†" if p < 0.05 else ""
            text[n] = f"{nid[n]}  {q[0] * 100:.0f}%{flag}"
            rows.append((nid[n], len(rcs[n]), d.get("pp1", "NA"), *q, *f, d.get("length", "NA"),
                         f"{nm['L']} + {nm['R']}  |  {nm['S']} + {nm['O']}", alt1, alt2, p,
                         ",".join(sorted(T.parse_tip(t)[0] if T.parse_tip(t)[0] != "genome"
                                         else T.display_species(t).split("_")[-1] + "_genome"
                                         for t in rcs[n]))))

        with open(os.path.join(a.out, f"astral_{mode}.quartets.tsv"), "w") as fh:
            fh.write("node\tn_tips\tpp1\tq1\tq2\tq3\tf1\tf2\tf3\tbranch_length_CU\t"
                     "q1_topology\tq2_topology\tq3_topology\tp_q2_vs_q3\tclade\n")
            for r in rows:
                fh.write("\t".join(f"{v:.4g}" if isinstance(v, float) else str(v) for v in r) + "\n")

        fig, ax = plt.subplots(figsize=(8.5, 9))
        fig.patch.set_facecolor(T.SURFACE)
        sub = ("Pies: quartet frequencies around each branch. Node text: ID  q1 (%)"
               + ("; † q2 ≠ q3 (chi-square p < 0.05)" if mode == "unweighted" else "")
               + ". Alternatives per node in the .tsv.  " + T.MISLABEL_NOTE)
        T.draw_cladogram(ax, rooted, node_text=text, node_pies=pies, pie_colors=PIE_COLORS, pie_size=16,
                         title=f"ASTRAL quartet support ({mode} quartets, {len(T.read_trees(T.GENE_TREES))} gene trees)",
                         subtitle=sub)
        handles = [Patch(facecolor=c, edgecolor="#d0cfca", label=l) for c, l in zip(
            PIE_COLORS, ["q1: species-tree topology", "q2: alternative 1", "q3: alternative 2"])]
        T.bottom_legends(fig, ax, [("Quartet topology", handles, False),
                                   ("Species", T.species_legend_handles(), True)])
        T.save(fig, os.path.join(a.out, f"astral_{mode}.quartet_pies"))
        plt.close(fig)
        print(f"[astral_quartets] {mode}: {len(rows)} branches -> {a.out}/astral_{mode}.quartets.tsv")


if __name__ == "__main__":
    main()
