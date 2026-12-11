#!/usr/bin/env python
"""
Build PhyloNet NEXUS files (InferNetwork_MPL) from preprocessed gene trees.

Everything lives in one analysis folder (one per outgroup), e.g.
  output/aula_mesochaete/
      genetrees/   <- made by prep_genetrees.py (input here)
      nexus/       <- made by this script
      runs/        <- PhyloNet outputs, written later by run_phylonet.sh

Input  (from prep_genetrees.py):
  <analysis>/genetrees/taxon_map.txt
  <analysis>/genetrees/<set>/genetrees.tre        one rooted Newick per line
  <analysis>/genetrees/<set>/genetrees_loci.txt   locus name per line (used as tree names)

Output:
  <analysis>/nexus/<set>/<set>_h<h>_rep<r>.nex    main runs   (sets x h x reps)
  <analysis>/nexus/jobs_main.tsv                  manifest for the main SLURM array
  <analysis>/nexus/pilot/<set>_h<h>_pilot.nex     pilot runs
  <analysis>/nexus/jobs_pilot.tsv                 manifest for the pilot SLURM array

Manifest columns: task_id  set  h  rep  seed  nexus  output
(task_id = SLURM_ARRAY_TASK_ID; output = file the SLURM script writes stdout to)

Default design: sets bs0 bs50 bs95, h = 0..3, 3 replicates (different seeds)
-> 36 main jobs; pilot = bs50 h1 and bs50 h3 (2 jobs).

PhyloNet command (options verified on PhyloNet 3.8.5, see test/TEST_RESULTS.md):
  InferNetwork_MPL (all) <h> -a <map> -x <runs> -n <nret> -di -pl <threads> -rs <seed>;
  (-o / -po / -h are intentionally not used)

Usage:
  python -I make_nexus.py \
      --analysis-dir /blue/mcdaniel/seyeonkim/w.pablo/phylonet/output/aula_mesochaete \
      --pilot bs50:0 bs50:1 bs50:3
"""

import argparse
import os
import re
import sys

NAME_OK = re.compile(r"^[A-Za-z0-9_]+$")


def read_lines(path):
    with open(path) as fh:
        return [l.strip() for l in fh if l.strip()]


def load_set(genetrees, set_name):
    d = os.path.join(genetrees, set_name)
    trees = read_lines(os.path.join(d, "genetrees.tre"))
    loci = read_lines(os.path.join(d, "genetrees_loci.txt"))
    if len(trees) != len(loci):
        sys.exit(f"[{set_name}] {len(trees)} trees but {len(loci)} locus names")
    for locus in loci:
        if not NAME_OK.match(locus):
            sys.exit(f"[{set_name}] locus name not NEXUS-safe: {locus}")
    if len(set(loci)) != len(loci):
        sys.exit(f"[{set_name}] duplicated locus names")
    return trees, loci


def taxa_in_map(taxon_map):
    body = taxon_map.strip().lstrip("<").rstrip(">")
    taxa = set()
    for block in body.split(";"):
        _, members = block.split(":")
        taxa.update(m.strip() for m in members.split(","))
    return taxa


def check_tips(trees, map_taxa, set_name):
    tip_re = re.compile(r"[(,]([A-Za-z0-9_]+)")
    seen = set()
    for t in trees:
        seen.update(tip_re.findall(t))
    unknown = seen - map_taxa
    if unknown:
        sys.exit(f"[{set_name}] tips not in taxon map: {sorted(unknown)}")


def nexus_text(trees, loci, cmd):
    lines = ["#NEXUS", "", "BEGIN TREES;"]
    lines += [f"Tree gt_{locus} = {nw}" if nw.endswith(";") else f"Tree gt_{locus} = {nw};"
              for locus, nw in zip(loci, trees)]
    lines += ["END;", "", "BEGIN PHYLONET;", cmd, "END;", ""]
    return "\n".join(lines)


def mpl_command(h, taxon_map, n_runs, n_ret, threads, seed):
    return (f"InferNetwork_MPL (all) {h} -a {taxon_map} -x {n_runs} -n {n_ret} "
            f"-di -pl {threads} -rs {seed};")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--analysis-dir", required=True,
                    help="e.g. output/aula_mesochaete (must contain genetrees/)")
    ap.add_argument("--sets", nargs="+", default=["bs0", "bs50", "bs95"])
    ap.add_argument("--h", nargs="+", type=int, default=[0, 1, 2, 3])
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--pilot", nargs="+", default=["bs50:1", "bs50:3"],
                    help="pilot runs as set:h")
    ap.add_argument("-x", "--n-runs", type=int, default=50, help="-x: independent searches")
    ap.add_argument("-n", "--n-ret", type=int, default=5, help="-n: networks returned")
    ap.add_argument("--threads", type=int, default=16, help="-pl; must match SLURM --cpus-per-task")
    ap.add_argument("--base-seed", type=int, default=20261108)
    args = ap.parse_args()

    analysis = os.path.abspath(args.analysis_dir)
    args.genetrees = os.path.join(analysis, "genetrees")
    args.outdir = os.path.join(analysis, "nexus")
    args.runsdir = os.path.join(analysis, "runs")
    if not os.path.isdir(args.genetrees):
        sys.exit(f"{args.genetrees} not found - run prep_genetrees.py first")
    print(f"analysis: {analysis}")

    taxon_map = read_lines(os.path.join(args.genetrees, "taxon_map.txt"))[0]
    map_taxa = taxa_in_map(taxon_map)

    data = {}
    for s in sorted(set(args.sets) | {p.split(":")[0] for p in args.pilot}):
        trees, loci = load_set(args.genetrees, s)
        check_tips(trees, map_taxa, s)
        data[s] = (trees, loci)
        print(f"[{s}] {len(trees)} gene trees")

    header = "task_id\tset\th\trep\tseed\tnexus\toutput\n"

    # ---- main runs -------------------------------------------------------------
    rows = []
    task = 0
    for si, s in enumerate(args.sets):
        trees, loci = data[s]
        os.makedirs(os.path.join(args.outdir, s), exist_ok=True)
        for h in args.h:
            for r in range(1, args.reps + 1):
                task += 1
                seed = args.base_seed + si * 1000 + h * 100 + r      # unique per job
                tag = f"{s}_h{h}_rep{r}"
                nex = os.path.join(args.outdir, s, f"{tag}.nex")
                out = os.path.join(args.runsdir, s, f"{tag}.out")
                cmd = mpl_command(h, taxon_map, args.n_runs, args.n_ret, args.threads, seed)
                with open(nex, "w") as fh:
                    fh.write(nexus_text(trees, loci, cmd))
                rows.append(f"{task}\t{s}\t{h}\t{r}\t{seed}\t{nex}\t{out}\n")
    with open(os.path.join(args.outdir, "jobs_main.tsv"), "w") as fh:
        fh.write(header + "".join(rows))

    # ---- pilot runs ------------------------------------------------------------
    prow = []
    os.makedirs(os.path.join(args.outdir, "pilot"), exist_ok=True)
    for i, p in enumerate(args.pilot, 1):
        s, h = p.split(":")
        h = int(h)
        trees, loci = data[s]
        seed = args.base_seed + 900000 + h
        tag = f"{s}_h{h}_pilot"
        nex = os.path.join(args.outdir, "pilot", f"{tag}.nex")
        out = os.path.join(args.runsdir, "pilot", f"{tag}.out")
        cmd = mpl_command(h, taxon_map, args.n_runs, args.n_ret, args.threads, seed)
        with open(nex, "w") as fh:
            fh.write(nexus_text(trees, loci, cmd))
        prow.append(f"{i}\t{s}\t{h}\tpilot\t{seed}\t{nex}\t{out}\n")
    with open(os.path.join(args.outdir, "jobs_pilot.tsv"), "w") as fh:
        fh.write(header + "".join(prow))

    print(f"main : {len(rows)} jobs -> {os.path.join(args.outdir, 'jobs_main.tsv')}  (sbatch --array=1-{len(rows)})")
    print(f"pilot: {len(prow)} jobs -> {os.path.join(args.outdir, 'jobs_pilot.tsv')}  (sbatch --array=1-{len(prow)})")


if __name__ == "__main__":
    main()
