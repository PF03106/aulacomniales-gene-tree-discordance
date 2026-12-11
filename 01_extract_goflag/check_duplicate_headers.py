#!/usr/bin/env python3
import os
import glob
import argparse
from collections import Counter

def parse_args():
    parser = argparse.ArgumentParser(description="Check for duplicate sequence headers in FASTA files.")
    parser.add_argument("-d", "--dir", required=True, help="Target directory containing FASTA files")
    parser.add_argument("-o", "--output", default="duplicate_headers_summary.tsv", help="Output summary TSV path")
    return parser.parse_args()

def check_fasta_duplicates(file_path):
    headers = []
    tokens = []  # ID before the first space (the name IQ-TREE uses)

    with open(file_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith(">"):
                full_header = line.strip()[1:]
                token = full_header.split()[0] if full_header else ""
                headers.append(full_header)
                tokens.append(token)

    total_seqs = len(tokens)
    
    # Count duplicates (by first word, as IQ-TREE reads names)
    token_counts = Counter(tokens)
    duplicate_tokens = {k: v for k, v in token_counts.items() if v > 1}

    return total_seqs, duplicate_tokens

def main():
    args = parse_args()

    extensions = ("*.fa", "*.fas", "*.fasta", "*.fna")
    fasta_files = []
    for ext in extensions:
        fasta_files.extend(glob.glob(os.path.join(args.dir, ext)))
        fasta_files.extend(glob.glob(os.path.join(args.dir, f"*_trim{ext[1:]}")))
    
    fasta_files = sorted(list(set(fasta_files)))

    if not fasta_files:
        print(f"[WARNING] No FASTA files found in {args.dir}")
        return

    print(f"Scanning {len(fasta_files)} files in: {args.dir}")
    print("=" * 80)

    summary_records = []
    total_duplicated_files = 0

    for fpath in fasta_files:
        fname = os.path.basename(fpath)
        total_seqs, dups = check_fasta_duplicates(fpath)

        if dups:
            total_duplicated_files += 1
            dup_details = "; ".join([f"{name} (x{cnt})" for name, cnt in dups.items()])
            summary_records.append({
                "File": fname,
                "Total_Taxa": total_seqs,
                "Duplicate_Count": sum(dups.values()) - len(dups),
                "Duplicated_IDs": dup_details
            })
            print(f"[!] DUPLICATE FOUND: {fname} (Total: {total_seqs})")
            for name, cnt in dups.items():
                print(f"    - ID: '{name}' appears {cnt} times")

    # Write the result TSV
    with open(args.output, "w", encoding="utf-8") as out:
        out.write("File\tTotal_Taxa\tDuplicate_Count\tDuplicated_IDs\n")
        for rec in summary_records:
            out.write(f"{rec['File']}\t{rec['Total_Taxa']}\t{rec['Duplicate_Count']}\t{rec['Duplicated_IDs']}\n")

    print("=" * 80)
    print(f"Summary: {total_duplicated_files} / {len(fasta_files)} files have duplicate headers.")
    print(f"Detailed TSV report saved to: {args.output}")

if __name__ == "__main__":
    main()