#!/usr/bin/env python
"""
Prepare HyDe input from the concatenated supermatrix.

Uses the SAME samples and species assignment as the PhyloNet analysis
(<analysis>/genetrees/rename.tsv: Aulacomnium 5 spp + the outgroup genus;
P087_WF04 and P088_WA03 are mapped to palustre there).

Output (<analysis>/hyde/):
  hyde_input.phy   sequential PHYLIP (short sample names, one line per sample)
  hyde_map.txt     sample <tab> species
  hyde_params.txt  values for run_hyde.py -n -t -s -o
  missing.tsv      per-sample proportion of missing/ambiguous sites

Usage:
  python -I hyde_prep.py --analysis-dir output/aula_mesochaete \
      --fasta /blue/mcdaniel/seyeonkim/w.pablo/loci2genes/output/probe_flank/species_tree_concat/probe_flank_supermatrix.fasta
"""

import argparse
import os
import sys


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--analysis-dir", required=True)
    ap.add_argument("--fasta", required=True)
    args = ap.parse_args()

    analysis = os.path.abspath(args.analysis_dir)
    outdir = os.path.join(analysis, "hyde")
    os.makedirs(outdir, exist_ok=True)

    rename = []
    with open(os.path.join(analysis, "genetrees", "rename.tsv")) as fh:
        fh.readline()
        for line in fh:
            orig, short, unit = line.rstrip("\n").split("\t")
            rename.append((orig, short, unit))

    seqs = read_fasta(args.fasta)
    missing = [o for o, _, _ in rename if o not in seqs]
    if missing:
        sys.exit(f"samples not in the FASTA: {missing}")
    lens = {len(seqs[o]) for o, _, _ in rename}
    if len(lens) != 1:
        sys.exit(f"sequences differ in length: {lens}")
    nsites = lens.pop()

    units = sorted({u for _, _, u in rename})
    aul = {"acuminatum", "androgynum", "heterostichum", "palustre", "turgidum"}
    outgroups = [u for u in units if u not in aul]
    if len(outgroups) != 1:
        sys.exit(f"expected one outgroup unit, got {outgroups}")

    width = max(len(s) for _, s, _ in rename) + 2
    with open(os.path.join(outdir, "hyde_input.phy"), "w") as fh:
        fh.write(f"{len(rename)} {nsites}\n")
        for o, s, _ in rename:
            fh.write(f"{s:<{width}}{seqs[o]}\n")
    with open(os.path.join(outdir, "hyde_map.txt"), "w") as fh:
        for _, s, u in rename:
            fh.write(f"{s}\t{u}\n")
    with open(os.path.join(outdir, "missing.tsv"), "w") as fh:
        fh.write("sample\tspecies\tprop_missing_or_ambiguous\n")
        for o, s, u in rename:
            q = seqs[o]
            good = sum(q.count(b) for b in "ACGT")
            fh.write(f"{s}\t{u}\t{1 - good / nsites:.3f}\n")
    with open(os.path.join(outdir, "hyde_params.txt"), "w") as fh:
        fh.write(f"NIND={len(rename)}\nNTAXA={len(units)}\nNSITES={nsites}\nOUTGROUP={outgroups[0]}\n")

    print(f"{len(rename)} samples, {len(units)} species ({', '.join(units)}), {nsites} sites")
    print(f"outgroup = {outgroups[0]}")
    print(f"-> {outdir}/hyde_input.phy, hyde_map.txt, hyde_params.txt, missing.tsv")


if __name__ == "__main__":
    main()
