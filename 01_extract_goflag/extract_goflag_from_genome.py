#!/usr/bin/env python3
"""
Find GoFlag loci in a genome and append the genome copy to the locus FASTA files.

Two modes (--mode auto picks one per genome; default):
  same  : the locus files contain samples of the genome's own species.
          Query = those samples. Filters: --min_cov, --min_pident. The aligned region is appended.
  cross : no sample of that species exists.
          Query = the PROBE-ONLY (exon) sequences of ALL samples in --cross_query_dir, searched with
          the more sensitive "blastn -task blastn". Filters: --cross_min_cov, --cross_min_pident, and
          the best genome region must clearly beat the second-best region (--max_second_ratio).
          When --probe_dir holds probe+flank loci, the exon hit is extended on both sides by the
          median flank length of that locus in the GoFlag samples.
          Every locus gets one line in <parent of out_dir>/<species>_<probe set>_cross_report.tsv
"""
import os
import re
import sys
import glob
import shutil
import argparse
import statistics
import subprocess
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq

def parse_args():
    parser = argparse.ArgumentParser(description="Filter probes by species, run BLAST, and append reverse-complemented best hit sequences.")
    parser.add_argument("--species", required=True, help="Target species prefix (e.g., Aulacomnium_turgidum)")
    parser.add_argument("--genome", required=True, help="Path to the reference genome FASTA file")
    parser.add_argument("--db", required=True, help="Path to the BLAST DB prefix")
    parser.add_argument("--probe_dir", required=True, help="Directory containing original probe locus FASTA files")
    parser.add_argument("--out_dir", required=True, help="Output directory containing copied locus FASTA files")
    parser.add_argument("--tmp_dir", required=True, help="Temporary directory for intermediate files")
    parser.add_argument("--threads", default="1", help="Number of CPU threads for BLAST")
    parser.add_argument("--min_cov", type=float, default=0.70, help="Minimum query coverage threshold (0.0 - 1.0, default: 0.70)")
    parser.add_argument("--min_pident", type=float, default=90.0, help="Minimum percent identity threshold (default: 90.0)")
    parser.add_argument("--mode", choices=["auto", "same", "cross"], default="auto", help="auto: same if the species has samples in probe_dir, otherwise cross")
    parser.add_argument("--cross_query_dir", default=None, help="cross mode: directory with probe-only (exon) locus files used as queries")
    parser.add_argument("--cross_min_cov", type=float, default=0.70, help="cross mode: minimum query coverage (default: 0.70)")
    parser.add_argument("--cross_min_pident", type=float, default=70.0, help="cross mode: minimum percent identity (default: 70.0)")
    parser.add_argument("--max_second_ratio", type=float, default=0.90, help="cross mode: skip a locus if bitscore(second-best region) / bitscore(best region) is above this (default: 0.90)")
    parser.add_argument("--exclude_query", default=None, help="cross mode: regex; samples whose header matches are not used as queries (for testing)")
    return parser.parse_args()

def extract_species_from_header(header_id):
    """
    Return the species string after the period (.) in a header.
    e.g. UFG_393201_P02_WA09.Aulacomnium_turgidum -> Aulacomnium_turgidum
    """
    clean_id = header_id.strip(">")
    if "." in clean_id:
        return clean_id.split(".", 1)[1].rstrip(".")
    return ""

def append_fasta_safely(file_path, header, seq_str):
    """Append a FASTA record, adding a newline first if the file does not end with one."""
    needs_newline = False
    if os.path.exists(file_path) and os.path.getsize(file_path) > 0:
        with open(file_path, "rb") as f:
            f.seek(-1, os.SEEK_END)
            last_char = f.read(1)
            if last_char not in (b"\n", b"\r"):
                needs_newline = True

    with open(file_path, "a") as f:
        if needs_newline:
            f.write("\n")
        f.write(f"{header}\n{seq_str}\n")

def read_degapped(path):
    """{sample id: gap-free upper-case sequence}"""
    return {r.id: str(r.seq).replace("-", "").upper() for r in SeqIO.parse(path, "fasta")}

def median_flanks(exon_seqs, flank_file):
    """Median flank length (left, right) of a locus: where each sample's exon sits in its flanked sequence."""
    left, right = [], []
    if os.path.exists(flank_file):
        for sid, full in read_degapped(flank_file).items():
            exon = exon_seqs.get(sid, "")
            i = full.find(exon) if exon else -1
            if i >= 0:
                left.append(i)
                right.append(len(full) - i - len(exon))
    return (int(statistics.median(left)), int(statistics.median(right))) if left else None

def contig_lengths(genome):
    if not os.path.exists(genome + ".fai"):
        subprocess.run(["samtools", "faidx", genome], check=True)
    with open(genome + ".fai") as fh:
        return {l.split("\t")[0]: int(l.split("\t")[1]) for l in fh}

def run_cross(args):
    """Queries = exon sequences of all other species (see module docstring)."""
    if not args.cross_query_dir:
        sys.exit("[ERROR] cross mode needs --cross_query_dir (probe-only locus files)")
    with_flank = os.path.realpath(args.probe_dir) != os.path.realpath(args.cross_query_dir)
    tag = os.path.basename(args.probe_dir.rstrip("/"))
    query_fa = os.path.join(args.tmp_dir, f"{args.species}_{tag}_cross_query.fa")
    blast_tsv = os.path.join(args.tmp_dir, f"{args.species}_{tag}_cross_blast.tsv")

    # 1. queries: every sample of every locus that also exists in probe_dir
    exons = {}
    n_query = 0
    with open(query_fa, "w") as out:
        for path in sorted(glob.glob(os.path.join(args.cross_query_dir, "L*.fas"))):
            locus = os.path.basename(path)
            if not os.path.exists(os.path.join(args.probe_dir, locus)):
                continue
            exons[locus] = read_degapped(path)
            for sid, seq in exons[locus].items():
                if not seq or (args.exclude_query and re.search(args.exclude_query, sid)):
                    continue
                out.write(f">{locus}|{sid}\n{seq}\n")
                n_query += 1
    if n_query == 0:
        sys.exit(f"[ERROR] no query sequences found in {args.cross_query_dir}")
    print(f"[{args.species}] CROSS mode: {n_query} exon queries from {len(exons)} loci. Running blastn -task blastn...")

    # 2. BLAST
    subprocess.run(["blastn", "-task", "blastn", "-query", query_fa, "-db", args.db, "-out", blast_tsv,
                    "-evalue", "1e-5", "-max_target_seqs", "20", "-num_threads", str(args.threads),
                    "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen"], check=True)
    hits = defaultdict(list)
    with open(blast_tsv) as fh:
        for line in fh:
            q, contig, pid, _, qs, qe, ss, se, _, bits, qlen = line.rstrip("\n").split("\t")
            locus, sid = q.split("|", 1)
            qs, qe, ss, se, qlen = int(qs), int(qe), int(ss), int(se), int(qlen)
            hits[locus].append({"sid": sid, "contig": contig, "pident": float(pid), "qs": qs, "qe": qe, "qlen": qlen,
                                "lo": min(ss, se), "hi": max(ss, se), "strand": "+" if ss <= se else "-",
                                "bits": float(bits), "cov": (qe - qs + 1) / qlen})

    # 3. best region per locus + paralog check, then extract and append
    size = contig_lengths(args.genome)
    report = os.path.join(os.path.dirname(os.path.abspath(args.out_dir)), f"{args.species}_{tag}_cross_report.tsv")
    counts = defaultdict(int)
    with open(report, "w") as rep:
        rep.write("locus\tstatus\tquery\tcontig\tstart\tend\tstrand\tpident\tcov\tbitscore\tsecond_ratio\tflank_left\tflank_right\tappended_bp\n")
        for locus in sorted(exons):
            good = [h for h in hits[locus] if h["cov"] >= args.cross_min_cov and h["pident"] >= args.cross_min_pident]
            if not good:
                status = "below_thresholds" if hits[locus] else "no_hit"
                counts[status] += 1
                rep.write(f"{locus}\t{status}" + "\t" * 12 + "\n")
                continue
            b = max(good, key=lambda h: (h["bits"], h["pident"]))
            # second-best region = best hit (any query) that does not overlap the chosen region
            second = max((h["bits"] for h in hits[locus]
                          if h["contig"] != b["contig"] or h["hi"] < b["lo"] or h["lo"] > b["hi"]), default=0.0)
            ratio = second / b["bits"]
            status, left, right, lo, hi, seq = "ambiguous", 0, 0, b["lo"], b["hi"], ""
            if ratio <= args.max_second_ratio:
                status = "added"
                if with_flank:
                    fl = median_flanks(exons[locus], os.path.join(args.probe_dir, locus))
                    if fl is None:
                        status = "added_no_flank"
                    else:
                        # also add the unaligned ends of the exon query, then the flanks
                        left, right = fl[0] + b["qs"] - 1, fl[1] + b["qlen"] - b["qe"]
                        down, up = (left, right) if b["strand"] == "+" else (right, left)
                        lo, hi = max(1, lo - down), min(size[b["contig"]], hi + up)
                fa = subprocess.run(["samtools", "faidx", args.genome, f"{b['contig']}:{lo}-{hi}"], capture_output=True, text=True, check=True).stdout
                seq = "".join(fa.split("\n")[1:])
                if b["strand"] == "-":
                    seq = str(Seq(seq).reverse_complement())
                target = os.path.join(args.out_dir, locus)
                if not os.path.exists(target):
                    shutil.copy2(os.path.join(args.probe_dir, locus), target)
                append_fasta_safely(target, f">{args.species}_genome probe={b['sid']} contig={b['contig']}:{lo}-{hi}({b['strand']}) "
                                            f"bitscore={b['bits']} cov={b['cov']*100:.1f}% pident={b['pident']:.1f}% mode=cross", seq.lower())
            counts[status] += 1
            rep.write(f"{locus}\t{status}\t{b['sid']}\t{b['contig']}\t{lo}\t{hi}\t{b['strand']}\t{b['pident']:.1f}\t{b['cov']:.2f}\t{b['bits']}\t{ratio:.2f}\t{left}\t{right}\t{len(seq)}\n")
    os.remove(query_fa)
    os.remove(blast_tsv)
    print(f"[{args.species}] " + ", ".join(f"{k}: {v}" for k, v in sorted(counts.items())))
    print(f"[{args.species}] Appended to {args.out_dir}; details: {report}")

def main():
    args = parse_args()
    if args.mode == "cross":
        run_cross(args)
        return
    
    # 1. Find the original probe files (regular files only)
    fasta_extensions = ("*.fa", "*.fas", "*.fasta", "*.fna")
    probe_files = []
    for ext in fasta_extensions:
        for filepath in glob.glob(os.path.join(args.probe_dir, ext)):
            if os.path.isfile(filepath):
                probe_files.append(filepath)
    probe_files.sort()

    if not probe_files:
        print(f"[WARNING] No FASTA files found in {args.probe_dir}")
        return

    probe_type_tag = os.path.basename(args.probe_dir.rstrip("/"))
    combined_query_fasta = os.path.join(args.tmp_dir, f"{args.species}_{probe_type_tag}_query.fa")
    blast_out_tsv = os.path.join(args.tmp_dir, f"{args.species}_{probe_type_tag}_blast.tsv")

    # 2. Collect the target species' sequences as queries (gaps removed)
    matched_count = 0
    with open(combined_query_fasta, "w") as out_q:
        for pfile in probe_files:
            filename = os.path.basename(pfile)
            for record in SeqIO.parse(pfile, "fasta"):
                sp_name = extract_species_from_header(record.id)
                if sp_name == args.species:
                    new_id = f"{filename}|{record.id}"
                    clean_seq = str(record.seq).replace("-", "")
                    out_q.write(f">{new_id}\n{clean_seq}\n")
                    matched_count += 1

    if matched_count == 0 and args.mode == "auto":
        os.remove(combined_query_fasta)
        print(f"[{args.species}] No sample of this species in {args.probe_dir}; using other species as queries.")
        run_cross(args)
        return

    if matched_count == 0:
        print(f"[WARNING] No probes matched species '{args.species}'. Skipping BLAST.")
        return

    print(f"[{args.species}] SAME-species mode: collected {matched_count} probes. Running BLASTN...")

    # 3. Run BLASTN (with qlen and sstrand)
    blast_cmd = [
        "blastn",
        "-query", combined_query_fasta,
        "-db", args.db,
        "-out", blast_out_tsv,
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen sstrand",
        "-num_threads", str(args.threads),
        "-max_target_seqs", "5"
    ]
    subprocess.run(blast_cmd, check=True)

    # 4. Parse BLAST results and pick the best hit (coverage and identity filters)
    best_hits = {}
    with open(blast_out_tsv, "r") as bf:
        for line in bf:
            cols = line.strip().split("\t")
            if len(cols) < 14:
                continue
            
            qseqid = cols[0]
            filename, orig_id = qseqid.split("|", 1)
            sseqid = cols[1]
            pident = float(cols[2])
            aln_length = int(cols[3])
            sstart, send = int(cols[8]), int(cols[9])
            evalue = float(cols[10])
            bitscore = float(cols[11])
            qlen = int(cols[12])
            sstrand = cols[13]  # 'plus' or 'minus'

            # Query coverage
            qcov = aln_length / qlen if qlen > 0 else 0.0

            # Filter: keep hits at or above the given coverage and identity
            if qcov < args.min_cov or pident < args.min_pident:
                continue

            current_score_tuple = (bitscore, -evalue, pident)
            if filename not in best_hits or current_score_tuple > best_hits[filename]["score_tuple"]:
                best_hits[filename] = {
                    "score_tuple": current_score_tuple,
                    "orig_id": orig_id,
                    "sseqid": sseqid,
                    "sstart": sstart,
                    "send": send,
                    "bitscore": bitscore,
                    "pident": pident,
                    "qcov": qcov,
                    "sstrand": sstrand
                }

    print(f"[{args.species}] {len(best_hits)} loci passed criteria (Cov >= {args.min_cov*100}%, Pident >= {args.min_pident}%). Extracting...")

    # 5. Make sure the samtools faidx index exists
    if not os.path.exists(args.genome + ".fai"):
        subprocess.run(["samtools", "faidx", args.genome], check=True)

    # 6. Extract the region from the genome, fix the strand and append
    appended_count = 0
    for filename, hit in sorted(best_hits.items()):
        contig = hit["sseqid"]
        sstart = hit["sstart"]
        send = hit["send"]
        orig_id = hit["orig_id"]
        sstrand = hit["sstrand"]

        # Coordinates for samtools (always smaller to larger)
        start_coord = min(sstart, send)
        end_coord = max(sstart, send)
        region = f"{contig}:{start_coord}-{end_coord}"
        
        faidx_cmd = ["samtools", "faidx", args.genome, region]
        faidx_result = subprocess.run(faidx_cmd, capture_output=True, text=True, check=True)
        
        lines = [l.strip() for l in faidx_result.stdout.strip().split("\n") if not l.startswith(">")]
        raw_seq = "".join(lines)
        
        # Determine the strand and reverse-complement if needed
        # Reverse-complement when sstrand is 'minus' or sstart > send
        if sstrand == "minus" or sstart > send:
            final_seq = str(Seq(raw_seq).reverse_complement())
            strand_symbol = "-"
            coord_str = f"{send}-{sstart}"
        else:
            final_seq = raw_seq
            strand_symbol = "+"
            coord_str = f"{sstart}-{send}"

        # Lower case, to match the existing probe sequences in alignment viewers
        final_seq = final_seq.lower()

        target_locus_file = os.path.join(args.out_dir, filename)
        if not os.path.exists(target_locus_file):
            orig_locus_file = os.path.join(args.probe_dir, filename)
            shutil.copy2(orig_locus_file, target_locus_file)

        # Header format
        out_header = f">{args.species}_genome probe={orig_id} contig={contig}:{coord_str}({strand_symbol}) bitscore={hit['bitscore']} cov={hit['qcov']*100:.1f}% pident={hit['pident']:.1f}%"
        
        append_fasta_safely(target_locus_file, out_header, final_seq)
        appended_count += 1

    # Remove temporary files
    if os.path.exists(combined_query_fasta):
        os.remove(combined_query_fasta)
    if os.path.exists(blast_out_tsv):
        os.remove(blast_out_tsv)

    print(f"[{args.species}] Appended {appended_count} sequences to {args.out_dir}")

if __name__ == "__main__":
    main()
