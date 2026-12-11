#!/usr/bin/env python3
# this code is to extract the Aulacomnium sequence from each locus file

import os
import sys
import glob
from Bio import SeqIO

if len(sys.argv) < 3:
    print(f"Usage: python {sys.argv[0]} <input_dir_or_glob_pattern> <output_fasta>", file=sys.stderr)
    sys.exit(1)

input_arg = sys.argv[1]
output_file = sys.argv[2]

if os.path.isdir(input_arg):
    fasta_files = sorted(glob.glob(os.path.join(input_arg, "L*.fas")))
else:
    fasta_files = sorted(glob.glob(input_arg))

if not fasta_files:
    print(f"Error: No FASTA files found matching: {input_arg}", file=sys.stderr)
    sys.exit(1)

extracted_count = 0

with open(output_file, "w") as out_f:
    for fpath in fasta_files:
        filename = os.path.basename(fpath)
        # extract locus id (e.g., 'L1.fas' -> 'L1')
        locus_id = os.path.splitext(filename)[0]
        
        try:
            records = list(SeqIO.parse(fpath, "fasta"))
        except Exception as e:
            print(f"Warning: Failed to parse {fpath}: {e}", file=sys.stderr)
            continue

        if not records:
            continue

        target_rec = None
        
        # 1st: Aulacomnium_turgidum
        for r in records:
            if "Aulacomnium_turgidum" in r.id:
                target_rec = r
                break
        
        # 2nd: other species in Aulacomnium genus (e.g., Aulacomnium_androgynum)
        if target_rec is None:
            for r in records:
                if "Aulacomnium" in r.id:
                    target_rec = r
                    break
        
        # 3rd: If there's no Aulacomnium sequence, choose the longest valid sequence
        if target_rec is None:
            target_rec = max(
                records,
                key=lambda r: len(str(r.seq).replace("-", "").replace("?", "").replace("N", ""))
            )

        clean_seq = str(target_rec.seq).replace("-", "").replace("?", "")
        
        if len(clean_seq) == 0:
            continue

        new_header = f"{locus_id}_{target_rec.id}"
        out_f.write(f">{new_header}\n{clean_seq}\n")
        extracted_count += 1

print(f"Successfully extracted {extracted_count} sequences into {output_file}")