#!/bin/bash
#SBATCH --job-name=extract_probes
#SBATCH --output=logs/extract_probes_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16gb
#SBATCH --time=24:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

#set -euo pipefail

# 0. Set dir, file path
## input
BASE_DIR="/blue/mcdaniel/seyeonkim/w.pablo/extract_goflag_from_genome"
GENOME_LIST="${GENOME_LIST:-${BASE_DIR}/scripts/input_genome_list_full_flank.tsv}"
GOFLAG_PROBE_DIR="/blue/mcdaniel/p.aguadoramsay/AulacomniumLoci/probe-only"
GOFLAG_PROBE_FLANK_DIR="/blue/mcdaniel/p.aguadoramsay/DegappedLoci/"

## output
OUT_DIR="${OUT_DIR:-${BASE_DIR}/output}"
OUT_PROBE_ONLY="${OUT_DIR}/probe_only"
OUT_PROBE_FLANK="${OUT_DIR}/full_probe_flank"
TMP_DIR="${BASE_DIR}/tmp_blast"

## query mode: auto  = same-species samples as queries if the species is in the locus files,
##                     otherwise exon (probe-only) sequences of all other species
##             same / cross = force one of them.   e.g. sbatch --export=ALL,MODE=cross <this script>
MODE="${MODE:-auto}"
## RUN_PROBE_ONLY: no  = only probe+flank is extracted (default)
##                 yes = also write the probe-only (exon) set.   e.g. sbatch --export=ALL,RUN_PROBE_ONLY=yes <this script>
RUN_PROBE_ONLY="${RUN_PROBE_ONLY:-no}"
N_FAIL=0

## script
EXTRACT_SCRIPT="${BASE_DIR}/scripts/extract_goflag_from_genome.py"

## mkdir
mkdir -p logs "$OUT_PROBE_FLANK" "$TMP_DIR"
[ "$RUN_PROBE_ONLY" = "yes" ] && mkdir -p "$OUT_PROBE_ONLY"

# 1. copy original fasta file to the output file
## .fas files
echo "[$(date)] Copying original locus files to output directories..."
[ "$RUN_PROBE_ONLY" = "yes" ] && cp "${GOFLAG_PROBE_DIR}"/L*.fas "$OUT_PROBE_ONLY"
cp "${GOFLAG_PROBE_FLANK_DIR}"/L*.fas "$OUT_PROBE_FLANK"

# 2. load modules
module load ncbi_blast || true
module load python || true
module load samtools || true

# 3. Blast goflag fies, extract sequence, append to the output files respecively(probe, probe+flank)
while read -r SPECIES GENOME_PATH || [ -n "$SPECIES" ]; do

# Remove Windows line endings (\r) first so that header comparisons work
    SPECIES=$(echo "$SPECIES" | tr -d '\r')
    GENOME_PATH=$(echo "$GENOME_PATH" | tr -d '\r')

    # Skip empty lines, comments (#) and the 'species' header
    [[ -z "$SPECIES" || "$SPECIES" =~ ^# || "${SPECIES,,}" == "species" ]] && continue

    echo "=================================================="
    echo "[$(date)] Processing Species: ${SPECIES}"
    echo "Genome File: ${GENOME_PATH}"
    echo "=================================================="

    if [[ ! -f "$GENOME_PATH" ]]; then
        echo "[ERROR] Genome file not found: $GENOME_PATH"
        N_FAIL=$((N_FAIL + 1))
        continue
    fi

    DB_PREFIX="${TMP_DIR}/${SPECIES}_db"
    makeblastdb -in "$GENOME_PATH" -dbtype nucl -out "$DB_PREFIX"

    # (1) Probe-only (skipped unless RUN_PROBE_ONLY=yes)
    if [ "$RUN_PROBE_ONLY" = "yes" ]; then
        echo "-> Running pipeline for PROBE-ONLY..."
        python3 "$EXTRACT_SCRIPT" \
            --species "$SPECIES" \
            --genome "$GENOME_PATH" \
            --db "$DB_PREFIX" \
            --probe_dir "$GOFLAG_PROBE_DIR" \
            --out_dir "$OUT_PROBE_ONLY" \
            --tmp_dir "$TMP_DIR" \
            --mode "$MODE" \
            --cross_query_dir "$GOFLAG_PROBE_DIR" \
            --threads "${SLURM_CPUS_PER_TASK:-2}" || N_FAIL=$((N_FAIL + 1))
    fi

    # (2) Probe-flanking
    echo "-> Running pipeline for PROBE-FLANKING..."
    python3 "$EXTRACT_SCRIPT" \
        --species "$SPECIES" \
        --genome "$GENOME_PATH" \
        --db "$DB_PREFIX" \
        --probe_dir "$GOFLAG_PROBE_FLANK_DIR" \
        --out_dir "$OUT_PROBE_FLANK" \
        --tmp_dir "$TMP_DIR" \
        --mode "$MODE" \
        --cross_query_dir "$GOFLAG_PROBE_DIR" \
        --threads "${SLURM_CPUS_PER_TASK:-2}" || N_FAIL=$((N_FAIL + 1))

    rm -f "${DB_PREFIX}".*

done < "$GENOME_LIST"

if [ "$N_FAIL" -gt 0 ]; then
    echo "[$(date)] Finished with $N_FAIL failed step(s); see the [ERROR] / Python messages above."
    exit 1
fi
echo "[$(date)] All tasks completed successfully!"