#!/bin/bash
#SBATCH --job-name=locus_tree
#SBATCH --output=locus_tree_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4gb
#SBATCH --time=02:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# One gene tree from one locus FASTA: degap -> MAFFT -> trimAl -> IQ-TREE.
# Same settings as the main pipeline (trim_iqtree.sh): trimAl -gt 0.2, IQ-TREE -m MFP -B 1000.
#
# Usage:
#   1) edit the four variables below (or set them in the environment, e.g.
#      INPUT_FASTA=/path/x.fas OUT_DIR=/path/out bash run_single_locus_tree.sh)
#   2) bash run_single_locus_tree.sh        (small loci run in a minute or two)
#      or sbatch run_single_locus_tree.sh
#
# The input file is only read, never modified.

set -euo pipefail

# ======================= EDIT HERE =======================================================
INPUT_FASTA="${INPUT_FASTA:-/blue/mcdaniel/p.aguadoramsay/AulacomniumLoci/probe-flanking/L200.fas}"
OUT_DIR="${OUT_DIR:-/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/test_L200_all_taxa}"
# Keep only headers matching this regex (grep -E). Empty = keep every sequence.
#   e.g. KEEP_PATTERN="Aulacomnium|Mesochaete"
KEEP_PATTERN="${KEEP_PATTERN:-}"
THREADS="${THREADS:-2}"
# =========================================================================================

module load mafft
module load trimal
module load iq-tree/3.1.2

PREFIX=$(basename "$INPUT_FASTA"); PREFIX="${PREFIX%.*}"
mkdir -p "$OUT_DIR"
cd "$OUT_DIR"

SEL="${PREFIX}.selected.fasta"
# never write over the input (e.g. when the input already sits in OUT_DIR)
if [ "$(readlink -f "$INPUT_FASTA")" = "$(readlink -f "$OUT_DIR/$SEL")" ]; then
    echo "ERROR: input and output file are the same: $INPUT_FASTA"; exit 1
fi

# 1. select sequences + remove alignment gaps (input may already be aligned)
awk -v pat="$KEEP_PATTERN" '
    /^>/ { keep = (pat == "" || $0 ~ pat); if (keep) print; next }
    keep { gsub(/-/, ""); print }
' "$INPUT_FASTA" > "$SEL"
echo "[$(date)] sequences kept: $(grep -c '>' "$SEL")"

# 2. align
mafft --auto --thread "$THREADS" --quiet "$SEL" > "${PREFIX}.aln.fasta"

# 3. trim: keep columns with gaps in at most 80% of sequences
trimal -in "${PREFIX}.aln.fasta" -out "${PREFIX}.trim.fasta" -gt 0.2

# 4. tree: ModelFinder + 1000 ultrafast bootstraps
iqtree -s "${PREFIX}.trim.fasta" -st DNA -m MFP -B 1000 -T "$THREADS" -seed 1 \
       --prefix "${PREFIX}" --redo --quiet

echo "[$(date)] done"
grep -E "^Input data|parsimony informative|Best-fit model" "${PREFIX}.iqtree"
echo "Tree: ${OUT_DIR}/${PREFIX}.treefile   (open in FigTree; node labels = UFBoot)"
