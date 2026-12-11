#!/usr/bin/env python3
"""Helpers for the gCF / sCF analysis (IQ-TREE is run by run_gcf_scf.sh).

  python gcf_scf.py prep      --out DIR   write the reference trees IQ-TREE is given (-te)
  python gcf_scf.py summarize --out DIR   parse <tree>.cf.stat + .cf.branch -> tables + figures

Reference trees:
  concat : the IQ-TREE treefile as is (its SH-aLRT/aBayes/UFBoot labels end up in the
           'Label' column of cf.stat)
  astral : topology only (ASTRAL branch lengths are coalescent units and tips have none;
           IQ-TREE re-estimates substitution branch lengths on the fixed topology)

Outputs per tree (in DIR):
  <tree>.cf_summary.tsv          one row per branch: node ID (same as cladogram/phyparts
                                 numbering), clade, gCF, gDF1, gDF2, gDFP, sCF, sDF1, sDF2, support
  <tree>.gcf_scf_cladogram.pdf   rooted cladogram labelled gCF / sCF
  <tree>.gcf_vs_scf.pdf          gCF vs sCF scatter (Minh et al. 2020 style)
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import treeutil as T  # noqa: E402


def prep(out, names):
    os.makedirs(out, exist_ok=True)
    for name in names:
        t = T.read_trees(T.SPECIES_TREES[name])[0]
        dst = os.path.join(out, f"{name}.ref.tre")
        with open(dst, "w") as fh:
            if name == "concat":
                fh.write(T.write_newick(t, lengths=True, labels=True) + "\n")
            else:
                fh.write(T.write_newick(t, lengths=False, labels=False) + "\n")
        print(f"[gcf_scf] reference tree: {dst}")


def read_cf_stat(path):
    rows, header = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = f
                continue
            r = dict(zip(header, f))
            rows[r["ID"]] = r
    return rows


def fnum(x):
    try:
        v = float(x)
        return v if not math.isnan(v) else None
    except (TypeError, ValueError):
        return None


def summarize(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for name in T.SPECIES_TREES:
        runs = {}
        for run in ("gcf", "scf"):
            stat = os.path.join(out, f"{name}.{run}.cf.stat")
            branch = os.path.join(out, f"{name}.{run}.cf.branch")
            if os.path.exists(stat) and os.path.exists(branch):
                runs[run] = (read_cf_stat(stat), T.read_trees(branch)[0])
        if not runs:
            print(f"[gcf_scf] {name}: no cf.stat files -> skipped")
            continue
        # the two IQ-TREE runs number branches independently -> join them by clade
        by_clade = {}
        for run, (rows, bt) in runs.items():
            r_t = T.root_on(bt, T.outgroup_of(bt))
            for n, c in T.clade_sets(r_t).items():
                if not n.is_leaf() and n.parent is not None and n.label is not None:
                    row = rows.get(str(n.label).split("/")[0])
                    if row:
                        d = by_clade.setdefault(c, {})
                        for kk, vv in row.items():
                            d[kk if kk != "ID" else f"ID_{run}"] = vv
        rt = T.ladderize(T.root_on(*(lambda t: (t, T.outgroup_of(t)))(next(iter(runs.values()))[1])))
        cs = T.clade_sets(rt)
        nid, k = {}, 0
        for n in rt.traverse():
            if not n.is_leaf():
                k += 1
                nid[n] = f"N{k}"

        table, text = [], {}
        for n in rt.traverse():
            r = by_clade.get(cs[n])
            if n.is_leaf() or n.parent is None or r is None:
                continue
            g, s = fnum(r.get("gCF")), fnum(r.get("sCF"))
            table.append((n, r, g, s))
            text[n] = f"{nid[n]}  {g:.0f} / {s:.0f}" if g is not None and s is not None else nid[n]
        gN = len(T.read_trees(T.GENE_TREES))          # total gene trees given to --gcf

        cols = ["gCF", "gCF_N", "gDF1", "gDF1_N", "gDF2", "gDF2_N", "gDFP", "gDFP_N", "gN",
                "sCF", "sDF1", "sDF2", "sN", "Label", "Length"]
        with open(os.path.join(out, f"{name}.cf_summary.tsv"), "w") as fh:
            fh.write("node\tid_gcf_run\tid_scf_run\tn_tips\t" + "\t".join(cols) + "\tclade\n")
            for n, r, g, s in table:
                clade = ",".join(sorted(T.parse_tip(t)[0] if T.parse_tip(t)[0] != "genome"
                                        else T.parse_tip(t)[1].split("_")[-1] + "_genome" for t in cs[n]))
                fh.write(f"{nid[n]}\t{r.get('ID_gcf', 'NA')}\t{r.get('ID_scf', 'NA')}\t{len(cs[n])}\t" +
                         "\t".join(r.get(c, "NA") for c in cols) + f"\t{clade}\n")

        # --- cladogram with gCF / sCF ------------------------------------------------------
        fig, ax = plt.subplots(figsize=(8.5, 8.5))
        fig.patch.set_facecolor(T.SURFACE)
        T.draw_cladogram(ax, rt, node_text=text, text_fontsize=6.5,
                         title=f"gCF / sCF on the {name} tree ({gN} gene trees)",
                         subtitle="Node labels: ID  gCF / sCF (%). sCF = likelihood-based (--scfl 100).  "
                                  + T.MISLABEL_NOTE)
        T.bottom_legends(fig, ax, [("Species", T.species_legend_handles(), True)])
        T.save(fig, os.path.join(out, f"{name}.gcf_scf_cladogram"))
        plt.close(fig)

        # --- gCF vs sCF scatter ------------------------------------------------------------
        pts = [(g, s, nid[n], len(cs[n])) for n, r, g, s in table if g is not None and s is not None]
        if pts:
            fig, ax = plt.subplots(figsize=(5.2, 5))
            fig.patch.set_facecolor(T.SURFACE)
            ax.set_facecolor(T.SURFACE)
            ax.plot([0, 100], [0, 100], color="#c3c2b7", lw=1, zorder=0)
            ax.axhline(100 / 3, color="#c3c2b7", lw=0.8, ls=(0, (3, 3)), zorder=0)
            ax.scatter([p[1] for p in pts], [p[0] for p in pts], s=40, color="#2a78d6",
                       edgecolors=T.SURFACE, linewidths=1.5, zorder=2)
            for g, s, lab, _ in pts:
                ax.annotate(lab, (s, g), xytext=(4, 3), textcoords="offset points", fontsize=6.5,
                            color=T.INK2)
            ax.set_xlim(0, 100)
            ax.set_ylim(0, 100)
            ax.set_xlabel("sCF (%)", color=T.INK)
            ax.set_ylabel("gCF (%)", color=T.INK)
            ax.set_title(f"gCF vs sCF, {name} tree", loc="left", fontsize=10, color=T.INK)
            ax.text(1, 100 / 3 - 1, "33%: three quartet topologies equally frequent",
                    fontsize=5.5, color=T.INK2, ha="left", va="top")
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            for sp in ("left", "bottom"):
                ax.spines[sp].set_color("#c3c2b7")
            ax.tick_params(colors=T.INK2, labelsize=8)
            ax.grid(color="#ebeae5", lw=0.6)
            ax.set_axisbelow(True)
            T.save(fig, os.path.join(out, f"{name}.gcf_vs_scf"))
            plt.close(fig)
        print(f"[gcf_scf] {name}: {len(table)} branches summarized -> {out}/{name}.cf_summary.tsv")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["prep", "summarize"])
    ap.add_argument("--out", default=os.path.join(T.OUT_DIR, "gcf_scf"))
    ap.add_argument("--trees", nargs="+", default=list(T.SPECIES_TREES), choices=list(T.SPECIES_TREES),
                    help="prep only: which reference trees to write")
    a = ap.parse_args()
    prep(a.out, a.trees) if a.step == "prep" else summarize(a.out)


if __name__ == "__main__":
    main()
