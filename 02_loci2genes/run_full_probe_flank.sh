#!/bin/bash
#SBATCH --job-name=full_probe_flank
#SBATCH --output=/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/logs/run_full_probe_flank_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16gb
#SBATCH --time=12:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# Full dataset with flanking regions, from the GoFlag loci to gene supercontigs.
#
#   extract : copy the GoFlag loci (DegappedLoci) and add the genome copies of every genome in
#             extract_goflag_from_genome/scripts/input_genome_list_full_flank.tsv
#               -> extracted_probe_sets/full_probe_flank/L*.fas   (existing files are replaced)
#   blast   : place every locus on the A. turgidum genome (one representative sequence per locus),
#             then search again with ALL samples for loci that were not placed
#               -> output/test_blast_aultur/aultur_full_probe_flank_combined.tsv
#   super   : MAFFT per locus, trim overlaps between neighbouring loci, join loci per gene
#               -> output/full_probe_flank/supercontigs/concatenated_genes/genes/*_supercontig.fasta
#
# Usage:
#   sbatch run_full_probe_flank.sh                          all three steps
#   sbatch run_full_probe_flank.sh super                    only the listed step(s)
#   bash   run_full_probe_flank.sh extract blast            the two short steps without SLURM (a few minutes)

set -euo pipefail

W="/blue/mcdaniel/seyeonkim/w.pablo"
SCRIPTS="$W/loci2genes/scripts"
EXTRACT_SH="$W/extract_goflag_from_genome/scripts/extract_goflag_from_genome.sh"

NAME="full_probe_flank"
SETS_DIR="$W/extract_goflag_from_genome/extracted_probe_sets"
LOCI="$SETS_DIR/$NAME"
BLAST_PREFIX="$W/loci2genes/output/test_blast_aultur/aultur_${NAME}"
export SLURM_CPUS_PER_TASK="${SLURM_CPUS_PER_TASK:-4}"

STEPS=("$@")
[ ${#STEPS[@]} -eq 0 ] && STEPS=(extract blast super)
for s in "${STEPS[@]}"; do
    case "$s" in extract|blast|super) ;; *) echo "Unknown step: $s (use extract, blast, super)"; exit 1 ;; esac
done

for step in "${STEPS[@]}"; do
    echo "################ [$(date)] step: $step"
    case "$step" in
    extract)
        cd "$W/extract_goflag_from_genome"
        OUT_DIR="$SETS_DIR" RUN_PROBE_ONLY=no MODE=auto bash "$EXTRACT_SH"
        ;;
    blast)
        LOCI_DIR="$LOCI" QUERY_FILE="${BLAST_PREFIX}_rep_queries.fasta" \
            BLAST_OUT="${BLAST_PREFIX}_rep_blast_results.tsv" bash "$SCRIPTS/blast_aultur.sh"
        # loci without a hit: BLAST every sample (all species) with the more sensitive blastn;
        # a hit that falls on an already placed locus is not accepted
        source /home/seyeonkim/miniconda3/etc/profile.d/conda.sh
        conda activate R_env
        module load ncbi_blast
        python "$SCRIPTS/rescue_unplaced_loci.py" --loci-dir "$LOCI" --task blastn --max-overlap 0.5 \
            --blast-file "${BLAST_PREFIX}_rep_blast_results.tsv" --out-prefix "$BLAST_PREFIX" \
            --threads "$SLURM_CPUS_PER_TASK"
        ;;
    super)
        [ -s "${BLAST_PREFIX}_combined.tsv" ] || { echo "ERROR: run the blast step first"; exit 1; }
        INPUT_ALN_DIR="$LOCI" BLAST_FILE="${BLAST_PREFIX}_combined.tsv" RUN_NAME="$NAME" \
            bash "$SCRIPTS/construct_supercontigs.sh"
        ;;
    esac
done
echo "################ [$(date)] done: ${STEPS[*]}"
