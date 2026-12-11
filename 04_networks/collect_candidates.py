#!/usr/bin/env python
"""
Summarize the InferNetwork_MPL runs and pick candidate networks for re-scoring.

Why: MPL's branch-length optimisation stops at different local optima in each
run (the same topology got different scores in different reps), so MPL scores
cannot be used to compare h0..h3. We therefore collect the candidate
TOPOLOGIES found by MPL and re-score all of them in one consistent way
(rescore_prep.py -> CalGTProb -o, full likelihood).

Candidate rule:
  every topology that was the #1 network of at least one run (any set, any h)
  + extra networks given with --extra NAME=NEWICK (e.g. ones discussed by hand)

Input : <analysis>/runs/<set>/<set>_h<h>_rep<r>.out
Output: <analysis>/rescore/mpl_runs.tsv     one line per run: best score + topology id
        <analysis>/rescore/candidates.tsv   name, n_retic, hybrid clades, how often #1, newick

Usage:
  python -I collect_candidates.py --analysis-dir output/aula_mesochaete \
      --extra "acu_pal_tur=(mesochaete,(heterostichum,(androgynum,((palustre,(acuminatum)#H1),(#H1,turgidum)))));"
"""

import argparse
import glob
import os
import re
import sys
from collections import OrderedDict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import netutils  # noqa: E402

SET_ORDER = {"bs0": 0, "bs50": 1, "bs95": 2}


def read_run(path):
    txt = open(path).read()
    scores = [float(x) for x in re.findall(r"Total log probability: (\S+)", txt)]
    nets = re.findall(r"Visualize in Dendroscope : (.*?;)", txt)
    if not scores or len(scores) != len(nets):
        sys.exit(f"cannot parse {path} (use -di in InferNetwork_MPL)")
    return list(zip(nets, scores))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--analysis-dir", required=True)
    ap.add_argument("--extra", nargs="*", default=[], help="NAME=NEWICK (topology only)")
    args = ap.parse_args()

    analysis = os.path.abspath(args.analysis_dir)
    outdir = os.path.join(analysis, "rescore")
    os.makedirs(outdir, exist_ok=True)

    runs = []
    for f in glob.glob(os.path.join(analysis, "runs", "*", "*.out")):
        tag = os.path.basename(f)[:-4]                 # bs50_h1_rep2
        s, h, r = tag.split("_")
        runs.append((s, int(h[1:]), int(r[3:]), read_run(f)))
    if not runs:
        sys.exit("no runs/*/*.out found")
    runs.sort(key=lambda x: (SET_ORDER.get(x[0], 9), x[0], x[1], x[2]))

    # topology ids in order of first appearance (best network of each run first)
    topo = OrderedDict()          # canonical -> dict(name, newick, n_best, where)
    def tid(newick):
        c = netutils.canonical(newick)
        if c not in topo:
            topo[c] = dict(newick=newick, n_best=0, where=[])
        return c

    for s, h, r, nets in runs:
        c = tid(nets[0][0])
        topo[c]["n_best"] += 1
        topo[c]["where"].append(f"{s}_h{h}_r{r}")

    cands = [c for c in topo if topo[c]["n_best"] > 0]
    # put the tree (0 reticulations) first, then by how often it was #1
    cands.sort(key=lambda c: (netutils.n_reticulations(topo[c]["newick"]), -topo[c]["n_best"]))
    names = {}
    for i, c in enumerate(cands, 1):
        names[c] = f"N{i:02d}"

    for e in args.extra:
        name, nw = e.split("=", 1)
        c = netutils.canonical(nw)
        if c in names:
            print(f"extra {name} is already candidate {names[c]}")
            continue
        topo[c] = dict(newick=nw.strip(), n_best=0, where=["extra"])
        names[c] = name
        cands.append(c)

    with open(os.path.join(outdir, "candidates.tsv"), "w") as fh:
        fh.write("name\tn_retic\thybrid_clades\tn_runs_best\tbest_in\tnewick\n")
        for c in cands:
            d = topo[c]
            fh.write(f"{names[c]}\t{netutils.n_reticulations(d['newick'])}\t"
                     f"{','.join(netutils.hybrid_clades(d['newick'])) or '-'}\t{d['n_best']}\t"
                     f"{';'.join(d['where'])}\t{d['newick']}\n")

    # per-run table (rank-1 network and score; scores only comparable within a set)
    with open(os.path.join(outdir, "mpl_runs.tsv"), "w") as fh:
        fh.write("set\th\trep\tbest_score\tbest_name\tbest_n_retic\tbest_newick\n")
        for s, h, r, nets in runs:
            nw, sc = nets[0]
            c = netutils.canonical(nw)
            fh.write(f"{s}\t{h}\t{r}\t{sc:.3f}\t{names.get(c, '-')}\t"
                     f"{netutils.n_reticulations(nw)}\t{nw}\n")

    print(f"{len(runs)} runs, {len(topo)} distinct best topologies + extras")
    for c in cands:
        d = topo[c]
        print(f"  {names[c]:<12} retic={netutils.n_reticulations(d['newick'])}  "
              f"#1 in {d['n_best']:>2} runs  {d['newick']}")
    print(f"-> {outdir}/candidates.tsv, {outdir}/mpl_runs.tsv")


if __name__ == "__main__":
    main()
