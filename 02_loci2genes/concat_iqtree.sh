#!/bin/bash
#SBATCH --job-name=concat_iqtree
#SBATCH --output=logs/concat_iqtree_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16gb
#SBATCH --time=24:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# Gene-partitioned concatenated (supermatrix) species tree with IQ-TREE.
# Needs the trimmed gene alignments from `trim_iqtree.sh trim`; the job stops if
# any gene supercontig has no trimmed file yet (prevents a partial supermatrix).
#
# Resubmitting after a time-out resumes from the IQ-TREE checkpoint.
# To recompute from scratch, set REDO=1:  sbatch --export=ALL,REDO=1 scripts/concat_iqtree.sh

set -euo pipefail

module load iq-tree
source /home/seyeonkim/miniconda3/etc/profile.d/conda.sh
conda activate R_env          # pandas + Biopython for 05_concat.py

BASE_DIR="/blue/mcdaniel/seyeonkim/w.pablo/loci2genes"
RUN_DIR="${RUN_DIR:-${BASE_DIR}/output/meso_aula_probe_flank}"
LABEL="meso_aula_probe_flank"
GENE_DIR="${RUN_DIR}/supercontigs/concatenated_genes/genes"
MAP_FILE="${RUN_DIR}/supercontigs/concatenated_genes/ordered_gene_map.tsv"
TRIM_DIR="${RUN_DIR}/trimmed_genes"
OUT_DIR="${RUN_DIR}/species_tree_concat"
CONCAT_SCRIPT="${BASE_DIR}/scripts/05_concat.py"

cd "$BASE_DIR"
mkdir -p logs "$OUT_DIR"

# 0. Make sure trimming is complete for every gene before building the supermatrix
missing=0
for g in "$GENE_DIR"/*.fasta; do
    b=$(basename "$g" .fasta)
    [ -s "$TRIM_DIR/${b}_trim.fasta" ] || { echo "Missing trimmed file: ${b}_trim.fasta"; missing=$((missing + 1)); }
done
if [ "$missing" -gt 0 ]; then
    echo "ERROR: $missing genes are not trimmed yet. Run 'trim_iqtree.sh trim' first."
    exit 1
fi

supermatrix="${OUT_DIR}/${LABEL}_supermatrix.fasta"
partition="${OUT_DIR}/${LABEL}_partition.txt"     # RAxML-style partition file
tree_prefix="${OUT_DIR}/${LABEL}_species_tree"

echo "=================================================="
echo "[$(date)] Gene-partitioned supermatrix: ${LABEL}"
echo "=================================================="

# 1. Concatenate trimmed gene alignments (sample ids kept, one partition per gene)
python3 "$CONCAT_SCRIPT" -i "$TRIM_DIR" -m "$MAP_FILE" -o "$supermatrix" -p "$partition"

# 2. IQ-TREE
# -p       : edge-linked proportional partition model
# -m MFP+MERGE : ModelFinder per partition + merging of similar partitions
# -st DNA  : skip type detection (ambiguity-rich sequences can break it)
# -B / -alrt / -abayes : UFBoot, SH-aLRT and aBayes support;  -bnni : UFBoot NNI correction
REDO_FLAG=()
[ "${REDO:-0}" = "1" ] && REDO_FLAG=(--redo)
echo "-> Running IQ-TREE species tree inference (${SLURM_CPUS_PER_TASK:-8} threads) ${REDO_FLAG[*]:-}"
iqtree -s "$supermatrix" \
       -p "$partition" \
       -st DNA \
       -m MFP+MERGE \
       -B 1000 \
       -alrt 1000 \
       -bnni \
       -abayes \
       -T "${SLURM_CPUS_PER_TASK:-8}" \
       -pre "$tree_prefix" \
       "${REDO_FLAG[@]}"

echo "[$(date)] Completed! Final species tree: ${tree_prefix}.treefile"
