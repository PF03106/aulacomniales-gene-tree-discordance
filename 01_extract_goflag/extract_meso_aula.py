#!/usr/bin/env python3
"""
Keep only Mesochaete (2 spp.) and Aulacomnium (5 spp.) sequences in every
probe_flank locus file.

Input : extracted_probe_sets/probe_flank/*.fas
Output: extracted_probe_sets/meso_aula_probe_flank/*.fas  (same file names)
        extracted_probe_sets/meso_aula_probe_flank_summary.tsv

Two header formats are present in the input:
  >UFG_393202_P096_WB12.Mesochaete_undulata                 (GoFlag sample)
  >Aulacomnium_androgynum_genome probe=... contig=...       (genome hit)
For GoFlag samples the species is the part after the first '.', for genome
hits it is the first whitespace-delimited token without the '_genome' suffix.

The original files are never modified. Sequence lines are copied unchanged
(no degapping / realignment here; that is done later by MAFFT).

Usage:
  python3 scripts/extract_meso_aula.py               # keep genome hits
  python3 scripts/extract_meso_aula.py --no-genome   # drop *_genome hits
"""

import argparse
import glob
import os
import sys
from collections import Counter

BASE_DIR = "/blue/mcdaniel/seyeonkim/w.pablo/extract_goflag_from_genome"
IN_DIR = os.path.join(BASE_DIR, "extracted_probe_sets/probe_flank")
OUT_DIR = os.path.join(BASE_DIR, "extracted_probe_sets/meso_aula_probe_flank")
SUMMARY = os.path.join(BASE_DIR, "extracted_probe_sets/meso_aula_probe_flank_summary.tsv")

# The 7 target species. Anything outside this set is removed.
KEEP_SPECIES = [
    "Mesochaete_taxiforme",
    "Mesochaete_undulata",
    "Aulacomnium_acuminatum",
    "Aulacomnium_androgynum",
    "Aulacomnium_heterostichum",
    "Aulacomnium_palustre",
    "Aulacomnium_turgidum",
]
KEEP_GENERA = {"Mesochaete", "Aulacomnium"}


def parse_species(header):
    """Return (species, is_genome_hit) for a FASTA header line (without '>')."""
    first = header.split()[0]
    if first.startswith("UFG_"):
        # GoFlag sample: UFG_<plate>_<well>.<Genus_species>
        return first.split(".", 1)[1] if "." in first else first, False
    if first.endswith("_genome"):
        # Genome-derived hit: <Genus_species>_genome probe=... contig=...
        return first[: -len("_genome")], True
    return first, False


def read_fasta(path):
    """Yield (header_without_gt, list_of_sequence_lines) records in file order."""
    header, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, seq
                header, seq = line[1:], []
            elif header is not None and line.strip():
                seq.append(line)
    if header is not None:
        yield header, seq


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", default=IN_DIR)
    ap.add_argument("--out-dir", default=OUT_DIR)
    ap.add_argument("--summary", default=SUMMARY)
    ap.add_argument("--no-genome", action="store_true",
                    help="also remove *_genome hits (A. androgynum / A. turgidum genomes)")
    ap.add_argument("--min-seqs", type=int, default=1,
                    help="do not write loci with fewer kept sequences than this (default 1)")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.in_dir, "*.fas")))
    if not files:
        sys.exit(f"No .fas files found in {args.in_dir}")
    if os.path.abspath(args.in_dir) == os.path.abspath(args.out_dir):
        sys.exit("Output directory must differ from input directory (inputs are never overwritten).")
    os.makedirs(args.out_dir, exist_ok=True)

    kept_total, removed_total = Counter(), Counter()
    unexpected = Counter()   # target genera but species not in KEEP_SPECIES
    rows = []
    n_written = n_skipped = 0

    for path in files:
        locus = os.path.basename(path)
        kept_records = []
        kept_sp = Counter()
        for header, seq in read_fasta(path):
            species, is_genome = parse_species(header)
            genus = species.split("_")[0]
            label = species + ("_genome" if is_genome else "")

            if species in KEEP_SPECIES and not (is_genome and args.no_genome):
                # Skip records whose sequence is empty or gap/N only
                residues = "".join(seq).replace("-", "").replace("?", "").upper().replace("N", "")
                if not residues:
                    removed_total[label + " (empty)"] += 1
                    continue
                kept_records.append((header, seq))
                kept_sp[species] += 1
                kept_total[label] += 1
            else:
                if genus in KEEP_GENERA and species not in KEEP_SPECIES:
                    unexpected[species] += 1
                removed_total[label] += 1

        missing = [s for s in KEEP_SPECIES if kept_sp[s] == 0]
        written = len(kept_records) >= args.min_seqs
        if written:
            with open(os.path.join(args.out_dir, locus), "w") as out:
                for header, seq in kept_records:
                    out.write(">" + header + "\n")
                    out.write("\n".join(seq) + "\n")
            n_written += 1
        else:
            # Remove a stale output from an earlier run so the folder matches this run
            stale = os.path.join(args.out_dir, locus)
            if os.path.exists(stale):
                os.remove(stale)
            n_skipped += 1

        rows.append([locus, str(len(kept_records)),
                     str(sum(1 for s in KEEP_SPECIES if kept_sp[s] > 0)),
                     "yes" if written else "no",
                     ",".join(missing) if missing else "-"])

    # Per-locus summary table
    with open(args.summary, "w") as fh:
        fh.write("locus\tn_seqs_kept\tn_species_present\twritten\tmissing_species\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    # Console report
    print(f"Input files : {len(files)}  ({args.in_dir})")
    print(f"Written     : {n_written}  ->  {args.out_dir}")
    print(f"Not written : {n_skipped}  (fewer than {args.min_seqs} kept sequences)")
    print(f"Genome hits : {'removed' if args.no_genome else 'kept'}")
    print("\nKept sequences by label:")
    for k, v in sorted(kept_total.items()):
        print(f"  {k:32s}{v}")
    print("\nRemoved sequences by label:")
    for k, v in sorted(removed_total.items()):
        print(f"  {k:32s}{v}")
    if unexpected:
        print("\nWARNING: Aulacomnium/Mesochaete names not in KEEP_SPECIES were removed:")
        for k, v in sorted(unexpected.items()):
            print(f"  {k:32s}{v}")
    n_all7 = sum(1 for r in rows if r[2] == str(len(KEEP_SPECIES)))
    print(f"\nLoci with all {len(KEEP_SPECIES)} species: {n_all7} / {len(files)}")
    print(f"Summary table: {args.summary}")


if __name__ == "__main__":
    main()
