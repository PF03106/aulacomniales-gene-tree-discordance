#!/usr/bin/env python3
"""Combine GoFlag sequences of one locus with the copies UVfinder extracted from moss genomes
(U-, V- or autosome-located), cut to the GoFlag locus region, so that one gene tree shows
which genome copy (female U / male V) each GoFlag sample groups with.

Genome copies come from UVfinder: <uvfinder>/05_extracted/<Sxxx>/All/<GENE>.fasta
(headers like  >S024_G5892_R1_U orig:...  ; last field U / V / A / N = chromosome type).
Each genome copy is probe +/- 1000 bp, so it is trimmed to the part that BLASTs to the GoFlag
sequences (blastn -task blastn; the hit span of all GoFlag queries is kept, reverse-complemented
when needed). Copies without a hit are skipped.

Which genome copies are taken (all of them by default can be > 200 sequences):
  --copy-types U V        every copy located on a U or V chromosome
  --samples S032 S045 ... extra samples whose copies are added whatever their type
                          (e.g. male genomes where the copy sits on an unplaced contig)

Output headers:  GENOME_<Genus_species>_<Sxxx>_<type>_<sex of genome>   (e.g. ..._U_female)

Example:
  python add_genome_gametologs.py \
      --goflag /blue/mcdaniel/p.aguadoramsay/AulacomniumLoci/probe-flanking/L200.fas \
      --keep-pattern "Aulacomnium|Mesochaete" --gene G5892 \
      --copy-types U V --samples S032 S045 S071 S209 S023 \
      --out L200_with_genome_copies.fasta
Needs `module load ncbi_blast`.
"""
import argparse
import csv
import os
import re
import subprocess
import sys
import tempfile

from Bio import SeqIO
from Bio.Seq import Seq

UVF = "/blue/mcdaniel/seyeonkim/UVfinder/results_all_moss"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--goflag", required=True, help="GoFlag locus FASTA (aligned or not)")
    ap.add_argument("--keep-pattern", default="", help="regex on GoFlag headers to keep (empty = all)")
    ap.add_argument("--gene", required=True, help="UVfinder gene name, e.g. G5892")
    ap.add_argument("--uvfinder", default=UVF)
    ap.add_argument("--copy-types", nargs="*", default=["U", "V"])
    ap.add_argument("--samples", nargs="*", default=[])
    ap.add_argument("--min-len", type=int, default=200, help="minimum trimmed genome-copy length")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    # GoFlag sequences
    pat = re.compile(a.keep_pattern) if a.keep_pattern else None
    gof = [(r.id, str(r.seq).replace("-", "").upper()) for r in SeqIO.parse(a.goflag, "fasta")
           if pat is None or pat.search(r.description)]
    print(f"[gametologs] GoFlag sequences kept: {len(gof)}")

    # genome sex + names
    sex, name = {}, {}
    with open(os.path.join(a.uvfinder, "02_sex_id", "all_samples_sex_assignment.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sex[r["sample_id"]] = {"U": "female", "V": "male"}.get(r["sex"], "unknown")
            name[r["sample_id"]] = f"{r['genus']}_{r['species']}"

    # genome copies to use
    copies = []
    ex = os.path.join(a.uvfinder, "05_extracted")
    for s in sorted(os.listdir(ex)):
        f = os.path.join(ex, s, "All", f"{a.gene}.fasta")
        if not os.path.exists(f):
            continue
        for r in SeqIO.parse(f, "fasta"):
            ctype = r.id.split("_")[-1]
            if ctype in a.copy_types or s in a.samples:
                hid = f"GENOME_{name.get(s, s)}_{s}_{ctype}_{sex.get(s, 'unknown')}_{r.id.split('_')[2]}"
                copies.append((hid, str(r.seq).upper()))
    print(f"[gametologs] genome copies selected: {len(copies)}")

    # trim each genome copy to the GoFlag region by BLAST
    kept = []
    with tempfile.TemporaryDirectory() as td:
        q = os.path.join(td, "q.fa")
        with open(q, "w") as fh:
            for i, s in gof:
                fh.write(f">{i}\n{s}\n")
        for hid, seq in copies:
            sfile = os.path.join(td, "s.fa")
            with open(sfile, "w") as fh:
                fh.write(f">s\n{seq}\n")
            out = subprocess.run(["blastn", "-task", "blastn", "-query", q, "-subject", sfile, "-evalue", "1e-10",
                                  "-outfmt", "6 qseqid sstart send bitscore"], capture_output=True, text=True,
                                 check=True).stdout.split("\n")
            hits = [ln.split("\t") for ln in out if ln]
            if not hits:
                print(f"   no hit: {hid}")
                continue
            plus = sum(float(h[3]) for h in hits if int(h[1]) <= int(h[2]))
            minus = sum(float(h[3]) for h in hits if int(h[1]) > int(h[2]))
            coords = [int(c) for h in hits for c in h[1:3]]
            lo, hi = min(coords), max(coords)
            sub = seq[lo - 1:hi]
            if minus > plus:
                sub = str(Seq(sub).reverse_complement())
            if len(sub) < a.min_len:
                print(f"   too short ({len(sub)} bp): {hid}")
                continue
            kept.append((hid, sub))
    print(f"[gametologs] genome copies written: {len(kept)}")

    with open(a.out, "w") as fh:
        for i, s in gof + kept:
            fh.write(f">{i}\n{s}\n")
    print(f"[gametologs] wrote {a.out} ({len(gof) + len(kept)} sequences)")


if __name__ == "__main__":
    main()
