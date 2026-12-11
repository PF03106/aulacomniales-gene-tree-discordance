#!/usr/bin/env python3
import os
import glob
import argparse
import pandas as pd
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

def parse_args():
    parser = argparse.ArgumentParser(description="Concatenate trimmed locus FASTA files into a gene-partitioned supermatrix.")
    parser.add_argument("-i", "--input_dir", required=True, help="Directory containing trimmed locus FASTA files (*_trim.fasta)")
    parser.add_argument("-m", "--map_file", required=True, help="TSV mapping file (e.g., ordered_gene_map.tsv)")
    parser.add_argument("-o", "--out_fasta", required=True, help="Output concatenated supermatrix FASTA path")
    parser.add_argument("-p", "--out_partition", required=True, help="Output partition file path (NEXUS/RAxML style)")
    return parser.parse_args()

def main():
    args = parse_args()

    # 1. Load the mapping table (locus_id -> target_gene, and locus order)
    map_df = pd.read_csv(args.map_file, sep="\t")
    # Make sure locus_id and target_gene are strings
    map_df["locus_id"] = map_df["locus_id"].astype(str)
    map_df["target_gene"] = map_df["target_gene"].astype(str)

    # 2. Index the trimmed locus FASTA files
    fasta_files = glob.glob(os.path.join(args.input_dir, "*_trim.fasta"))
    if not fasta_files:
        fasta_files = glob.glob(os.path.join(args.input_dir, "*.fasta"))
        fasta_files += glob.glob(os.path.join(args.input_dir, "*.fas"))

    locus_file_dict = {}
    for fpath in fasta_files:
        fname = os.path.basename(fpath)
        # L1_trim.fasta -> L1, or L1.fas -> L1
        locus_id = fname.split("_trim")[0].split(".")[0]
        locus_file_dict[locus_id] = fpath

    # Gene-level input (e.g. L4519_supercontig_trim.fasta from 04_build_supercontigs.py):
    # each file is already one gene, so use one partition per file named by the gene id,
    # ordered as the genes appear in the map file.
    if locus_file_dict and all(k.endswith("_supercontig") for k in locus_file_dict):
        locus_file_dict = {k[: -len("_supercontig")]: v for k, v in locus_file_dict.items()}
        gene_order = list(dict.fromkeys(map_df["target_gene"]))
        gene_order += sorted(g for g in locus_file_dict if g not in set(gene_order))
        map_df = pd.DataFrame({"locus_id": gene_order, "target_gene": gene_order})
        print(f"Gene-level alignments detected: {len(locus_file_dict)} gene supercontigs "
              f"-> one partition per gene (order from map file)")
    else:
        print(f"Loaded {len(map_df)} mappings. Found {len(locus_file_dict)} alignment files in {args.input_dir}")

    # 3. Load the data and collect every unique sample ID
    # Use the first word of each header as the key, so every sample stays separate
    all_samples = set()
    locus_alignments = {} # {locus_id: {'len': int, 'seqs': {sample_id: seq}}}

    for locus_id, fpath in locus_file_dict.items():
        records = list(SeqIO.parse(fpath, "fasta"))
        if not records:
            continue
        aln_len = len(records[0].seq)
        sample_dict = {}
        for r in records:
            # Keep the full sample ID before the first space (>aulacomnium_turgidum_1, >aulacomnium_turgidum_2, ...)
            sample_id = r.id.split()[0]
            sample_dict[sample_id] = str(r.seq)
            all_samples.add(sample_id)
        
        locus_alignments[locus_id] = {
            "len": aln_len,
            "seqs": sample_dict
        }

    print(f"Total unique samples across all loci: {len(all_samples)}")

    # 4. Group loci by gene, concatenate and compute partitions
    # Follow the gene order in map_df
    concatenated_seqs = {s_id: [] for s_id in all_samples}
    partition_lines = []
    current_pos = 1

    # Group loci by target_gene
    for gene, grp in map_df.groupby("target_gene", sort=False):
        gene_loci = grp["locus_id"].tolist()
        
        # Keep only loci that have an alignment file
        valid_loci = [loc for loc in gene_loci if loc in locus_alignments]
        if not valid_loci:
            continue

        gene_start_pos = current_pos
        
        # Join the loci of a gene in order
        for loc_id in valid_loci:
            loc_info = locus_alignments[loc_id]
            loc_len = loc_info["len"]
            loc_seqs = loc_info["seqs"]

            for s_id in all_samples:
                if s_id in loc_seqs:
                    concatenated_seqs[s_id].append(loc_seqs[s_id])
                else:
                    # Fill with missing data (?) when a sample lacks the locus
                    concatenated_seqs[s_id].append("?" * loc_len)

            current_pos += loc_len

        gene_end_pos = current_pos - 1
        
        # Add one partition line per gene
        partition_lines.append(f"DNA, {gene} = {gene_start_pos}-{gene_end_pos}")

    # Loci not in the mapping table become their own partitions
    mapped_loci = set(map_df["locus_id"].unique())
    unmapped_loci = sorted([loc for loc in locus_alignments if loc not in mapped_loci])

    if unmapped_loci:
        print(f"Notice: {len(unmapped_loci)} loci were not in the map file. Appending as separate partitions...")
        for loc_id in unmapped_loci:
            loc_info = locus_alignments[loc_id]
            loc_len = loc_info["len"]
            loc_seqs = loc_info["seqs"]

            start_pos = current_pos
            for s_id in all_samples:
                if s_id in loc_seqs:
                    concatenated_seqs[s_id].append(loc_seqs[s_id])
                else:
                    concatenated_seqs[s_id].append("?" * loc_len)
            current_pos += loc_len
            end_pos = current_pos - 1
            partition_lines.append(f"DNA, {loc_id} = {start_pos}-{end_pos}")

    # 5. Write the supermatrix FASTA
    out_records = []
    for s_id in sorted(all_samples):
        full_seq = "".join(concatenated_seqs[s_id])
        out_records.append(SeqRecord(Seq(full_seq), id=s_id, description=""))

    SeqIO.write(out_records, args.out_fasta, "fasta")
    print(f"[Done] Supermatrix written to: {args.out_fasta}")
    print(f"       Total matrix length: {current_pos - 1} bp | Total taxa: {len(out_records)}")

    # 6. Write the partition file
    with open(args.out_partition, "w") as pf:
        for line in partition_lines:
            pf.write(line + "\n")
    print(f"[Done] Partition file written to: {args.out_partition} (Total {len(partition_lines)} partitions)")

if __name__ == "__main__":
    main()