#!/bin/bash
#SBATCH --job-name=wastral
#SBATCH --output=logs/astral_only_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4gb
#SBATCH --time=01:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# Weighted ASTRAL species tree from the per-gene IQ-TREE trees (trim_iqtree.sh trees).
# Tips are individual samples (no -a mapping), as in the previous runs.

set -euo pipefail

BASE_DIR="/blue/mcdaniel/seyeonkim/w.pablo/loci2genes"
RUN_DIR="${RUN_DIR:-${BASE_DIR}/output/meso_aula_probe_flank}"
IQTREE_OUTPUT_DIR="${RUN_DIR}/iqtree_results"
ASTRAL_OUTPUT_DIR="${RUN_DIR}/astral_results"
GENE_TREES="${ASTRAL_OUTPUT_DIR}/all_gene_trees.tre"
SPECIES_TREE="${ASTRAL_OUTPUT_DIR}/gene_level_final_species_tree_astral.tre"

cd "$BASE_DIR"
mkdir -p "$ASTRAL_OUTPUT_DIR" logs

########################################################################################
# Step 3: wASTRAL
########################################################################################
echo "Concatenating gene trees..."
n_trees=$(find "$IQTREE_OUTPUT_DIR" -maxdepth 1 -name "*.treefile" | wc -l)
if [ "$n_trees" -eq 0 ]; then
    echo "ERROR: no gene trees in $IQTREE_OUTPUT_DIR (run 'trim_iqtree.sh trees' first)"
    exit 1
fi
# sorted, so the order of trees in the file is reproducible
find "$IQTREE_OUTPUT_DIR" -maxdepth 1 -name "*.treefile" | sort | xargs cat > "$GENE_TREES"
echo "Total gene trees collected: $(wc -l < "$GENE_TREES")"

echo "Running wASTRAL..."
module load aster/1.22

# Gene-tree branch supports are IQ-TREE UFBoot (0-100) -> default bootstrap weighting (-S)
# -R : more rounds of placement and subsampling (-r 16 -s 16 instead of 4/4) = more thorough search
# -t : use the CPUs requested from SLURM
wastral -i "$GENE_TREES" \
        -o "$SPECIES_TREE" \
        -R \
        -t "${SLURM_CPUS_PER_TASK:-4}" \
        2> "$ASTRAL_OUTPUT_DIR/astral_execution.log"

echo "Species tree inference complete! Output saved to $SPECIES_TREE"
