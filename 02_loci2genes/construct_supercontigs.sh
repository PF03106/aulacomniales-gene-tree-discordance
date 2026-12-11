#!/bin/bash
#SBATCH --job-name=supercontig
#SBATCH --output=logs/construct_supercontigs_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8gb
#SBATCH --time=24:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

set -euo pipefail

# 1. load modules and activate conda env.
module load mafft
source /home/seyeonkim/miniconda3/etc/profile.d/conda.sh
conda activate R_env

# 2. path setup
# INPUT_ALN_DIR, BLAST_FILE and RUN_NAME can be set from outside (see run_full_probe_flank.sh);
# the values below are only the defaults. Always use a new RUN_NAME for a new dataset. Previous runs used:
#   probe_only_final: INPUT_ALN_DIR=/blue/mcdaniel/p.aguadoramsay/final_loci_aligned
#                     BLAST_FILE=.../aultur_probe_only_rep_blast_results.tsv
#                     RUN_NAME=probe_only_final
# BLAST_FILE must be made from the same locus type (probe_only / probe_flank) as INPUT_ALN_DIR,
# because its coordinates are used to trim overlaps between neighbouring loci.
BASE_DIR="/blue/mcdaniel/seyeonkim/w.pablo/loci2genes"
INPUT_ALN_DIR="${INPUT_ALN_DIR:-/blue/mcdaniel/seyeonkim/w.pablo/extract_goflag_from_genome/extracted_probe_sets/meso_aula_probe_flank}"
BLAST_FILE="${BLAST_FILE:-${BASE_DIR}/output/test_blast_aultur/aultur_probe_flank_rep_blast_results.tsv}"
RUN_NAME="${RUN_NAME:-meso_aula_probe_flank}"

OUT_DIR="${BASE_DIR}/output/${RUN_NAME}/supercontigs"
DEGAPPED_DIR="${OUT_DIR}/degapped_loci"
REALIGNED_DIR="${OUT_DIR}/realigned_loci"
CONCAT_DIR="${OUT_DIR}/concatenated_genes"
PYTHON_SCRIPT="${BASE_DIR}/scripts/04_build_supercontigs.py"

cd "$BASE_DIR"
mkdir -p "$DEGAPPED_DIR" "$REALIGNED_DIR" "$CONCAT_DIR" logs

echo "Input : $INPUT_ALN_DIR"
echo "BLAST : $BLAST_FILE"
echo "Output: $OUT_DIR"

echo "Step 1: Removing gaps from original alignments..."
# degap all the L*.fas files
for fasta in "$INPUT_ALN_DIR"/*.fas; do
    base=$(basename "$fasta")
    awk '/^>/ {print; next} {gsub(/-/, ""); print}' "$fasta" > "$DEGAPPED_DIR/$base"
done

echo "Step 2: Re-aligning with MAFFT..."
for unaligned in "$DEGAPPED_DIR"/*.fas; do
    base=$(basename "$unaligned")

    # skip if the realigned file exists (not empty) and is not older than the input locus file
    if [ -s "$REALIGNED_DIR/$base" ] && [ ! "$INPUT_ALN_DIR/$base" -nt "$REALIGNED_DIR/$base" ]; then
        echo "Alignment for $base already exists, skipping..."
        continue
    fi

    # write to a temp file first so an interrupted job never leaves a partial alignment behind
    mafft --auto --thread "${SLURM_CPUS_PER_TASK:-8}" "$unaligned" > "$REALIGNED_DIR/$base.tmp"
    mv "$REALIGNED_DIR/$base.tmp" "$REALIGNED_DIR/$base"
done

echo "Step 3: Trimming overlaps and concatenating loci per gene..."
python3 "$PYTHON_SCRIPT" \
    --blast-file "$BLAST_FILE" \
    --aligned-dir "$REALIGNED_DIR" \
    --output-dir "$CONCAT_DIR"

echo "Pipeline completed successfully!"
