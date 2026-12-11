#!/usr/bin/env python3
"""
Build per-gene supercontigs by concatenating realigned GoFlag loci.

Gene membership comes from Breinholt et al. 2021 (supplementary 3, '1KP Locus').
Locus order within a gene and the overlap between neighbouring loci come from
BLAST of one representative sequence per locus (see 01_extract_query.py and
blast_aultur.sh) against the Aulacomnium turgidum genome.

Overlap handling (between locus i and the next locus i+1 on the same chromosome):
  * All loci are first put in genome (+) orientation (reverse complement when
    the BLAST hit is on the minus strand). Trimming is computed AFTER this.
  * BLAST hits often cover only part of a flanked locus. The unaligned query
    bases are kept as head (upstream) / tail (downstream), and each locus gets a
    projected extent: [g_start - head, g_end + tail].
  * If projected extents of i and i+1 overlap by more than MIN_OVERLAP bp:
      - locus i is cut right before the first aligned base of locus i+1
        (trim = g_end_i + tail_i - g_start_next + 1, never negative)
      - locus i+1 loses its unaligned head, plus leading alignment columns
        where only other samples have bases.
    Aligned bases are removed only where hits truly overlap; otherwise only
    unaligned bases are removed.
  * Base counts are converted to alignment columns using a reference sequence.
    The preferred reference is the sample that was used as the BLAST query, so
    BLAST coordinates map 1:1 to its bases. Fallbacks: any A. turgidum sequence
    -> longest Aulacomnium sequence -> longest sequence.

Every trimming decision is written to <output-dir>/trim_log.tsv.
"""

import argparse
import os
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

BASE = "/blue/mcdaniel/seyeonkim/w.pablo/loci2genes"

# Minimum overlap (bp) between neighbouring loci before trimming is applied
MIN_OVERLAP = 10

BLAST_COLS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen",
              "qstart", "qend", "sstart", "send", "evalue", "bitscore"]

COMPLEMENT = str.maketrans("ACGTRYKMBDHVNacgtrykmbdhvn", "TGCAYRMKVHDBNtgcayrmkvhdbn")


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", default=f"{BASE}/loci_2_gene_list_breinholt_2021.txt",
                    help="GoFlag locus-to-gene table (Breinholt et al. 2021, supp. 3)")
    ap.add_argument("--blast-file",
                    default=f"{BASE}/output/test_blast_aultur/aultur_probe_flank_rep_blast_results.tsv",
                    help="BLAST outfmt 6 of representative locus sequences vs the A. turgidum genome. "
                         "Must be made from the same locus type (probe_only / probe_flank) as --aligned-dir.")
    ap.add_argument("--aligned-dir", default=f"{BASE}/output/meso_aula_probe_flank/supercontigs/realigned_loci",
                    help="directory with realigned L*.fas files")
    ap.add_argument("--output-dir", default=f"{BASE}/output/meso_aula_probe_flank/supercontigs/concatenated_genes")
    return ap.parse_args()


def reverse_complement_alignment(seq_str):
    """Reverse complement an aligned sequence; gaps stay gaps."""
    return seq_str.translate(COMPLEMENT)[::-1]


def n_bases(seq_str):
    return len(seq_str) - seq_str.count("-")


def base_to_col(ref_seq, n):
    """Column index right after the n-th non-gap base of ref_seq (0 if n <= 0)."""
    if n <= 0:
        return 0
    seen = 0
    for i, ch in enumerate(ref_seq):
        if ch != "-":
            seen += 1
            if seen == n:
                return i + 1
    return len(ref_seq)


def first_col_of_base(ref_seq, n):
    """Column index of the n-th (1-based) non-gap base of ref_seq (len(ref_seq) if absent)."""
    seen = 0
    for i, ch in enumerate(ref_seq):
        if ch != "-":
            seen += 1
            if seen == n:
                return i
    return len(ref_seq)


def choose_reference(seqs, query_id):
    """Pick the sequence used to convert base counts into alignment columns."""
    if query_id in seqs:
        return query_id, "blast_query"
    for sid in seqs:
        if "Aulacomnium_turgidum" in sid:
            return sid, "fallback_turgidum"
    aula = [sid for sid in seqs if "Aulacomnium" in sid]
    pool = aula if aula else list(seqs)
    best = max(pool, key=lambda s: n_bases(seqs[s]))
    return best, "fallback_aulacomnium_longest" if aula else "fallback_longest"


def load_locus_map(metadata_file, blast_file):
    """Return a per-locus table with gene, genome position, strand and unaligned ends."""
    meta = pd.read_csv(metadata_file, sep="\t")
    meta["locus_id"] = "L" + meta["Locus"].astype(str)
    meta = meta.dropna(subset=["1KP Locus"])
    meta["target_gene"] = meta["1KP Locus"].apply(lambda x: str(x).split("_")[0])

    blast = pd.read_csv(blast_file, sep="\t", names=BLAST_COLS)
    # qseqid = <locus>_<sample id>, e.g. L100_UFG_393201_P02_WB09.Aulacomnium_turgidum
    blast["locus_id"] = blast["qseqid"].str.split("_", n=1).str[0]
    blast["query_id"] = blast["qseqid"].str.split("_", n=1).str[1]
    blast["g_start"] = blast[["sstart", "send"]].min(axis=1)
    blast["g_end"] = blast[["sstart", "send"]].max(axis=1)
    blast["is_reverse"] = blast["sstart"] > blast["send"]

    # Unaligned query bases outside the hit, expressed in genome (+) orientation:
    #   head = upstream (low genome coordinate) side, tail = downstream side
    fwd = ~blast["is_reverse"]
    blast["head_unaligned"] = (blast["qstart"] - 1).where(fwd, blast["qlen"] - blast["qend"])
    blast["tail_unaligned"] = (blast["qlen"] - blast["qend"]).where(fwd, blast["qstart"] - 1)
    # Projected extent of the whole query on the genome (assumes the unaligned ends are colinear)
    blast["p_start"] = blast["g_start"] - blast["head_unaligned"]
    blast["p_end"] = blast["g_end"] + blast["tail_unaligned"]

    best = (blast.sort_values(["locus_id", "bitscore"], ascending=[True, False])
                 .drop_duplicates("locus_id"))

    merged = pd.merge(meta[["locus_id", "target_gene"]],
                      best[["locus_id", "query_id", "sseqid", "g_start", "g_end", "sstart", "send",
                            "is_reverse", "qlen", "qstart", "qend",
                            "head_unaligned", "tail_unaligned", "p_start", "p_end"]],
                      on="locus_id", how="inner")
    # Sort by chromosome too, so loci of a gene hitting different chromosomes are never interleaved
    return merged.sort_values(["target_gene", "sseqid", "g_start"]).reset_index(drop=True)


def main():
    args = parse_args()
    if not os.path.isdir(args.aligned_dir):
        sys.exit(f"Aligned directory not found: {args.aligned_dir}")
    genes_out_dir = os.path.join(args.output_dir, "genes")
    os.makedirs(genes_out_dir, exist_ok=True)

    print("Step 1: Ordering loci per gene from BLAST results and metadata...")
    merged = load_locus_map(args.metadata, args.blast_file)
    merged.to_csv(os.path.join(args.output_dir, "ordered_gene_map.tsv"), sep="\t", index=False)

    print("Step 2: Trimming overlaps and concatenating loci per gene...")
    log_rows = []
    processed_genes = 0

    # Loci that are aligned and assigned to a gene but have no BLAST hit cannot be
    # placed; record them instead of dropping them silently
    # (see rescue_unplaced_loci.py to BLAST all samples of such loci)
    meta = pd.read_csv(args.metadata, sep="\t").dropna(subset=["1KP Locus"])
    gene_of = dict(zip("L" + meta["Locus"].astype(str),
                       meta["1KP Locus"].apply(lambda x: str(x).split("_")[0])))
    placed = set(merged["locus_id"])
    for fname in sorted(os.listdir(args.aligned_dir)):
        locus_id = fname[:-4] if fname.endswith(".fas") else None
        if locus_id in gene_of and locus_id not in placed:
            log_rows.append({"gene": gene_of[locus_id], "locus": locus_id, "status": "no_blast_hit"})

    for gene, grp in merged.groupby("target_gene", sort=False):
        # Only loci with a non-empty alignment take part, so a missing locus never
        # causes its neighbour to be trimmed against sequence that is not there
        loci = []
        for locus in grp.to_dict("records"):
            path = os.path.join(args.aligned_dir, f"{locus['locus_id']}.fas")
            if os.path.exists(path) and os.path.getsize(path) > 0:
                loci.append(locus)
            else:
                log_rows.append({"gene": gene, "locus": locus["locus_id"], "chrom": locus["sseqid"],
                                 "g_start": locus["g_start"], "g_end": locus["g_end"],
                                 "status": "missing_file"})
        concatenated_seqs = {}      # sample id -> concatenated sequence
        current_total_length = 0

        for i, locus in enumerate(loci):
            locus_id = locus["locus_id"]
            prev_ = loci[i - 1] if i > 0 else None
            next_ = loci[i + 1] if i < len(loci) - 1 else None

            # Overlaps with neighbours (same chromosome only), using projected extents:
            # the BLAST hit extended by the unaligned query bases on each side. Unaligned
            # flanks of neighbouring loci often cover the same genomic stretch even when
            # the hits themselves do not overlap.
            same_prev = prev_ is not None and prev_["sseqid"] == locus["sseqid"]
            same_next = next_ is not None and next_["sseqid"] == locus["sseqid"]
            ov_prev = prev_["p_end"] - locus["p_start"] + 1 if same_prev else 0
            ov_next = locus["p_end"] - next_["p_start"] + 1 if same_next else 0

            # Junction rule: this locus ends right before the first ALIGNED base of the
            # next locus, and the next locus loses its unaligned head. Aligned bases are
            # only removed where the hits truly overlap; otherwise only unaligned bases go.
            trim_start_bp = int(locus["head_unaligned"]) if ov_prev > MIN_OVERLAP else 0
            trim_end_bp = (max(0, int(locus["p_end"] - next_["g_start"] + 1))
                           if ov_next > MIN_OVERLAP else 0)
            hit_ov_next = locus["g_end"] - next_["g_start"] + 1 if same_next else 0

            note = []
            if next_ is not None and ov_next > MIN_OVERLAP and next_["g_end"] <= locus["g_end"]:
                note.append(f"{next_['locus_id']}_contained_in_this_locus")

            log = {"gene": gene, "order": i + 1, "locus": locus_id, "chrom": locus["sseqid"],
                   "g_start": locus["g_start"], "g_end": locus["g_end"],
                   "strand": "-" if locus["is_reverse"] else "+", "qlen": locus["qlen"],
                   "head_unaligned": locus["head_unaligned"], "tail_unaligned": locus["tail_unaligned"],
                   "proj_overlap_prev": ov_prev, "proj_overlap_next": ov_next,
                   "hit_overlap_next": hit_ov_next,
                   "trim_start_bp": trim_start_bp, "trim_end_bp": trim_end_bp,
                   "ref_id": "", "ref_source": "", "ref_bases": "",
                   "aln_cols": "", "kept_cols": 0, "status": "", "note": ";".join(note)}

            fasta_path = os.path.join(args.aligned_dir, f"{locus_id}.fas")
            records = list(SeqIO.parse(fasta_path, "fasta"))
            if not records:
                log["status"] = "empty_file"
                log_rows.append(log)
                continue

            # 1) Put every sequence in genome (+) orientation first
            seqs = {}
            for r in records:
                s = str(r.seq)
                seqs[r.id] = reverse_complement_alignment(s) if locus["is_reverse"] else s
            aln_len = len(next(iter(seqs.values())))

            # 2) Convert trimmed base counts to alignment columns on the reference
            #    - start (overlaps previous locus): drop everything before the first kept
            #      reference base, including leading columns where only other samples
            #      have bases (their longer upstream flank also overlaps the previous locus)
            #    - end (overlaps next locus): keep columns up to the last kept reference base
            start_col, end_col = 0, aln_len
            trim_start = ov_prev > MIN_OVERLAP
            trim_end = ov_next > MIN_OVERLAP
            if trim_start or trim_end:
                ref_id, ref_source = choose_reference(seqs, locus["query_id"])
                ref = seqs[ref_id]
                ref_total = n_bases(ref)
                if trim_start:
                    start_col = first_col_of_base(ref, trim_start_bp + 1)
                if trim_end:
                    end_col = base_to_col(ref, ref_total - trim_end_bp)
                log.update(ref_id=ref_id, ref_source=ref_source, ref_bases=ref_total)

            log["aln_cols"] = aln_len
            if end_col <= start_col:
                log["status"] = "dropped_fully_overlapped"
                log_rows.append(log)
                continue
            seg_len = end_col - start_col
            log["kept_cols"] = seg_len
            log["status"] = "trimmed" if seg_len < aln_len else "kept"
            log_rows.append(log)

            # 3) Append to the gene supercontig; pad samples missing on either side with gaps
            current = {sid: s[start_col:end_col] for sid, s in seqs.items()}
            # dict.fromkeys keeps first-seen order, so output sample order is reproducible
            for sid in dict.fromkeys(list(concatenated_seqs) + list(current)):
                if sid not in concatenated_seqs:
                    concatenated_seqs[sid] = "-" * current_total_length
                concatenated_seqs[sid] += current.get(sid, "-" * seg_len)
            current_total_length += seg_len

        if concatenated_seqs:
            out_records = [SeqRecord(Seq(seq), id=sid, description="")
                           for sid, seq in concatenated_seqs.items()]
            SeqIO.write(out_records, os.path.join(genes_out_dir, f"{gene}_supercontig.fasta"), "fasta")
            processed_genes += 1

    log_df = pd.DataFrame(log_rows)
    log_path = os.path.join(args.output_dir, "trim_log.tsv")
    log_df.to_csv(log_path, sep="\t", index=False)

    # Short report
    print(f"Genes written: {processed_genes}  ->  {genes_out_dir}")
    print("Locus status counts:")
    print(log_df["status"].value_counts().to_string())
    ref_used = log_df[log_df["ref_source"] != ""]["ref_source"].value_counts()
    if not ref_used.empty:
        print("Trimming reference used:")
        print(ref_used.to_string())
    n_contained = log_df["note"].fillna("").str.contains("contained").sum()
    if n_contained:
        print(f"WARNING: {n_contained} loci fully contain the next locus (see 'note' in trim_log.tsv)")
    print(f"Trim log: {log_path}")


if __name__ == "__main__":
    main()
