#!/usr/bin/env python3
"""
Rescue loci that have no hit in the representative BLAST results.

01_extract_query.py BLASTs only ONE representative sequence per locus. If that
sequence fails to hit the A. turgidum genome, the locus has no position and
04_build_supercontigs.py silently drops it. This script BLASTs EVERY sample of
such loci against the genome, keeps the best HSP (highest bitscore) and writes:

  <out-prefix>_rescue.tsv    rescued hits only (outfmt 6, same 12 columns)
  <out-prefix>_combined.tsv  original BLAST results + rescued hits
                             (pass this file to 04_build_supercontigs.py)
  <out-prefix>_rescue_log.tsv  one line per unplaced locus with the outcome

qseqid of rescued hits is <locus>_<sample id>, the same format as the original
results, so 04_build_supercontigs.py uses that sample as trimming reference.
Loci not in the gene table are ignored (they are never used for supercontigs).

Requires blastn on PATH (module load ncbi_blast).
"""

import argparse
import glob
import os
import subprocess
import sys
import tempfile

import pandas as pd
from Bio import SeqIO

BASE = "/blue/mcdaniel/seyeonkim/w.pablo/loci2genes"
BLAST_COLS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen",
              "qstart", "qend", "sstart", "send", "evalue", "bitscore"]


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci-dir", required=True,
                    help="directory with L*.fas (aligned or degapped; gaps are removed before BLAST)")
    ap.add_argument("--blast-file", required=True, help="original representative BLAST results (outfmt 6)")
    ap.add_argument("--out-prefix", required=True, help="prefix for the output files")
    ap.add_argument("--metadata", default=f"{BASE}/loci_2_gene_list_breinholt_2021.txt")
    ap.add_argument("--genome-db", default=f"{BASE}/inputs/aultur_renamed.fa",
                    help="BLAST nucleotide database of the A. turgidum genome")
    ap.add_argument("--task", default="megablast", choices=["megablast", "dc-megablast", "blastn"],
                    help="blastn task. More sensitive tasks find divergent hits, but check the log: "
                         "a low-identity hit may land on a neighbouring locus that is already placed "
                         "(e.g. L394 hit the L395 region at ~78%% identity because it is the same "
                         "sequence as L395).")
    ap.add_argument("--max-overlap", type=float, default=None,
                    help="do not rescue a locus if more than this fraction of its hit overlaps a locus "
                         "that is already placed (e.g. 0.5). Default: no check.")
    ap.add_argument("--threads", type=int, default=4)
    return ap.parse_args()


def main():
    args = parse_args()

    meta = pd.read_csv(args.metadata, sep="\t").dropna(subset=["1KP Locus"])
    meta["locus_id"] = "L" + meta["Locus"].astype(str)
    meta["target_gene"] = meta["1KP Locus"].apply(lambda x: str(x).split("_")[0])
    gene_of = dict(zip(meta["locus_id"], meta["target_gene"]))

    orig = pd.read_csv(args.blast_file, sep="\t", names=BLAST_COLS)
    orig["locus_id"] = orig["qseqid"].str.split("_", n=1).str[0]
    placed = set(orig["locus_id"])

    # Chromosome(s) of the already placed loci of each gene, used as a sanity check
    best = (orig.sort_values(["locus_id", "bitscore"], ascending=[True, False])
                .drop_duplicates("locus_id"))
    best["gene"] = best["locus_id"].map(gene_of)
    gene_chroms = best.dropna(subset=["gene"]).groupby("gene")["sseqid"].agg(lambda s: sorted(set(s)))

    files = sorted(glob.glob(os.path.join(args.loci_dir, "L*.fas")))
    unplaced = [f for f in files
                if os.path.basename(f)[:-4] in gene_of and os.path.basename(f)[:-4] not in placed]
    print(f"Loci in gene table without a BLAST hit: {len(unplaced)}")

    rescued_rows, log_rows = [], []
    with tempfile.TemporaryDirectory() as tmp:
        for path in unplaced:
            locus = os.path.basename(path)[:-4]
            query = os.path.join(tmp, f"{locus}.fa")
            n = 0
            with open(query, "w") as out:
                for r in SeqIO.parse(path, "fasta"):
                    seq = str(r.seq).replace("-", "").replace("?", "")
                    if seq:
                        out.write(f">{locus}_{r.id}\n{seq}\n")
                        n += 1
            if n == 0:
                log_rows.append([locus, gene_of[locus], 0, "no_sequences", "", "", "", ""])
                continue

            res = subprocess.run(
                ["blastn", "-task", args.task, "-db", args.genome_db, "-query", query,
                 "-outfmt", "6 " + " ".join(BLAST_COLS), "-num_threads", str(args.threads)],
                check=True, capture_output=True, text=True)
            lines = [l.split("\t") for l in res.stdout.strip().splitlines() if l]
            if not lines:
                log_rows.append([locus, gene_of[locus], n, "no_hit_any_sample", "", "", "", ""])
                continue

            hits = pd.DataFrame(lines, columns=BLAST_COLS)
            hits["bitscore"] = hits["bitscore"].astype(float)
            top = hits.sort_values("bitscore", ascending=False).iloc[0]
            if args.max_overlap is not None:
                lo, hi = sorted((int(top["sstart"]), int(top["send"])))
                same = best[best["sseqid"] == top["sseqid"]]
                b_lo, b_hi = same[["sstart", "send"]].min(axis=1), same[["sstart", "send"]].max(axis=1)
                ov = (b_hi.clip(upper=hi) - b_lo.clip(lower=lo) + 1).clip(lower=0) / (hi - lo + 1)
                if len(ov) and ov.max() > args.max_overlap:
                    other = same.loc[ov.idxmax(), "locus_id"]
                    log_rows.append([locus, gene_of[locus], n, f"not_rescued_overlaps_{other}",
                                     top["qseqid"].split("_", 1)[1], f"{top['sseqid']}:{top['sstart']}-{top['send']}",
                                     f"{top['length']}/{top['qlen']} bp, pident {top['pident']}, bits {top['bitscore']}",
                                     f"overlap {ov.max():.2f}"])
                    continue
            rescued_rows.append(top[BLAST_COLS].tolist())

            expected = gene_chroms.get(gene_of[locus], [])
            check = ("same_chrom_as_gene" if top["sseqid"] in expected
                     else "no_other_loci_placed" if not expected
                     else f"DIFFERENT_chrom(gene_on:{','.join(expected)})")
            log_rows.append([locus, gene_of[locus], n, "rescued", top["qseqid"].split("_", 1)[1],
                             f"{top['sseqid']}:{top['sstart']}-{top['send']}",
                             f"{top['length']}/{top['qlen']} bp, pident {top['pident']}, bits {top['bitscore']}",
                             check])

    rescue_df = pd.DataFrame(rescued_rows, columns=BLAST_COLS)
    rescue_df.to_csv(f"{args.out_prefix}_rescue.tsv", sep="\t", header=False, index=False)
    combined = (pd.concat([orig[BLAST_COLS], rescue_df], ignore_index=True)
                if not rescue_df.empty else orig[BLAST_COLS])
    combined.to_csv(f"{args.out_prefix}_combined.tsv", sep="\t", header=False, index=False)

    log = pd.DataFrame(log_rows, columns=["locus", "gene", "n_seqs", "status", "query_sample",
                                          "hit", "hit_stats", "chrom_check"])
    log.to_csv(f"{args.out_prefix}_rescue_log.tsv", sep="\t", index=False)
    if not log.empty:
        print(log.to_string(index=False))
    print(f"Combined BLAST file: {args.out_prefix}_combined.tsv")


if __name__ == "__main__":
    sys.exit(main())
