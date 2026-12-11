#!/usr/bin/env python
"""
Summarize the full-likelihood re-scoring (run_rescore.sh outputs).

For every set x subsample x candidate network:
  lnL  = optimized full log-likelihood (CalGTProb -o)
  k    = free parameters (internal branch lengths + one gamma per reticulation;
         see netutils.n_free_parameters)
  AIC  = 2k - 2 lnL
  BIC  = k ln(n) - 2 lnL       n = number of gene trees in that subsample
  dAIC / dBIC = value minus that of the tree (the candidate with 0 reticulations)
                negative = network fits better than the tree after the penalty

Then per set x candidate, across subsamples:
  median dAIC, median dBIC, how many subsamples the network beats the tree
  (dAIC < -2 and dBIC < -2), median gamma(s)

Reading the result: a reticulation is supported only if it beats the tree in
most subsamples AND in more than one set (bs0 / bs50 / bs95).

Output: <analysis>/rescore/rescore_all.tsv      every set x subsample x network
        <analysis>/rescore/rescore_summary.tsv  per set x network
Usage : python -I rescore_summary.py --analysis-dir output/aula_mesochaete
"""

import argparse
import math
import os
import re
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import netutils  # noqa: E402


def parse_out(path):
    """CalGTProb output: echo of the command, 'Species Network:', network, 'Total log probability'."""
    res = {}
    name = None
    net = None
    lines = open(path).read().splitlines()
    for i, l in enumerate(lines):
        if l.startswith("CalGTProb "):
            name = l.split()[1]
        elif l.startswith("Species Network:"):
            net = lines[i + 1].strip()
        elif l.startswith("Total log probability:"):
            res[name] = (float(l.split(":")[1]), net)
    return res


def gammas(newick):
    # hybrid edges look like  #H1:0.12::0.43  or  )#H1:0.12::0.57 ; keep the smaller gamma per H
    g = {}
    for h, val in re.findall(r"(#H\d+):[-0-9.eE]*::([-0-9.eE]+)", newick):
        g.setdefault(h, []).append(float(val))
    return [round(min(v), 3) for _, v in sorted(g.items())]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--analysis-dir", required=True)
    args = ap.parse_args()
    rdir = os.path.join(os.path.abspath(args.analysis_dir), "rescore")

    cands = {}
    with open(os.path.join(rdir, "candidates.tsv")) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(hdr, line.rstrip("\n").split("\t")))
            cands[row["name"]] = row
    trees = [n for n, r in cands.items() if r["n_retic"] == "0"]
    if len(trees) != 1:
        sys.exit(f"expected exactly one tree among candidates, got {trees}")
    tree = trees[0]

    allrows = []
    missing = 0
    with open(os.path.join(rdir, "jobs_rescore.tsv")) as fh:
        fh.readline()
        for line in fh:
            _, s, sub, seed, ntrees, nex, out = line.rstrip("\n").split("\t")
            if not os.path.exists(out):
                missing += 1
                continue
            res = parse_out(out)
            n = int(ntrees)
            if tree not in res:
                missing += 1
                continue
            stats = {}
            for name, (lnl, net) in res.items():
                k = netutils.n_free_parameters(cands[name]["newick"])
                stats[name] = (lnl, k, 2 * k - 2 * lnl, k * math.log(n) - 2 * lnl, net)
            t_aic, t_bic = stats[tree][2], stats[tree][3]
            for name, (lnl, k, aic, bic, net) in stats.items():
                allrows.append(dict(set=s, sub=int(sub), name=name, lnL=lnl, k=k, n=n,
                                    AIC=aic, BIC=bic, dAIC=aic - t_aic, dBIC=bic - t_bic,
                                    gamma=gammas(net), net=net))
    if missing:
        print(f"WARNING: {missing} subsample outputs missing or incomplete")
    if not allrows:
        sys.exit("no results yet")

    with open(os.path.join(rdir, "rescore_all.tsv"), "w") as fh:
        fh.write("set\tsub\tname\tn_trees\tk\tlnL\tAIC\tBIC\tdAIC_vs_tree\tdBIC_vs_tree\tgamma\toptimized_network\n")
        for r in allrows:
            fh.write(f"{r['set']}\t{r['sub']}\t{r['name']}\t{r['n']}\t{r['k']}\t{r['lnL']:.3f}\t"
                     f"{r['AIC']:.3f}\t{r['BIC']:.3f}\t{r['dAIC']:.3f}\t{r['dBIC']:.3f}\t"
                     f"{','.join(map(str, r['gamma'])) or '-'}\t{r['net']}\n")

    sets = sorted({r["set"] for r in allrows}, key=lambda x: int(x[2:]) if x[2:].isdigit() else 999)
    out = ["set\tname\tn_retic\thybrid_clades\tk\tn_subs\tmedian_dAIC\tmedian_dBIC\t"
           "subs_beating_tree_AIC\tsubs_beating_tree_BIC\tmedian_gamma"]
    print(f"\n{'set':<5} {'network':<14} {'ret':>3} {'k':>3} {'med dAIC':>9} {'med dBIC':>9} "
          f"{'win AIC':>8} {'win BIC':>8}  gamma   hybrid")
    for s in sets:
        for name, c in cands.items():
            rs = [r for r in allrows if r["set"] == s and r["name"] == name]
            if not rs:
                continue
            da = statistics.median(r["dAIC"] for r in rs)
            db = statistics.median(r["dBIC"] for r in rs)
            wa = sum(r["dAIC"] < -2 for r in rs)
            wb = sum(r["dBIC"] < -2 for r in rs)
            gs = [r["gamma"] for r in rs if r["gamma"]]
            mg = ",".join(f"{statistics.median(g[i] for g in gs):.2f}" for i in range(len(gs[0]))) if gs else "-"
            out.append(f"{s}\t{name}\t{c['n_retic']}\t{c['hybrid_clades']}\t{rs[0]['k']}\t{len(rs)}\t"
                       f"{da:.2f}\t{db:.2f}\t{wa}\t{wb}\t{mg}")
            print(f"{s:<5} {name:<14} {c['n_retic']:>3} {rs[0]['k']:>3} {da:>9.2f} {db:>9.2f} "
                  f"{wa:>4}/{len(rs):<3} {wb:>4}/{len(rs):<3}  {mg:<7} {c['hybrid_clades']}")
        print()
    with open(os.path.join(rdir, "rescore_summary.tsv"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"-> {rdir}/rescore_all.tsv, {rdir}/rescore_summary.tsv")
    print("dAIC/dBIC < 0: network better than the tree; win = subsamples with d < -2")


if __name__ == "__main__":
    main()
