#!/bin/bash
#SBATCH --job-name=gcf_scf
#SBATCH --output=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/logs/gcf_scf_%A_%a.log
#SBATCH --array=0-1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16gb
#SBATCH --time=24:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# Gene (gCF) and site (sCF, likelihood-based --scfl) concordance factors with IQ-TREE 3.1.2
# (the same version that built the concatenated tree).
# Array task 0 = concat tree, 1 = ASTRAL tree. The topology is fixed (-te); the merged
# partition models chosen for the concat tree (best_model.nex) are reused.
# The last task to finish also writes the tables and figures (gcf_scf.py summarize).
#
# Usage: sbatch run_gcf_scf.sh        (or via run_all.sh)

set -euo pipefail

TS=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats
IN=/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/output/meso_aula_probe_flank
OUT=$TS/output/gcf_scf
ALN=$IN/species_tree_concat/meso_aula_probe_flank_supermatrix.fasta
PART=$IN/species_tree_concat/meso_aula_probe_flank_species_tree.best_model.nex
GENES=$IN/astral_results/all_gene_trees.tre
TREES=(concat astral)
TREE=${TREES[${SLURM_ARRAY_TASK_ID:-0}]}
THREADS=${SLURM_CPUS_PER_TASK:-8}

module load iq-tree/3.1.2
source /home/seyeonkim/miniconda3/etc/profile.d/conda.sh
conda activate R_env

mkdir -p "$OUT"
python "$TS/scripts/gcf_scf.py" prep --out "$OUT" --trees "$TREE"

# IQ-TREE 3 does not allow --gcf together with --scfl -> two runs on the same fixed tree
echo "[$(date)] gCF for the $TREE tree"
iqtree -t "$OUT/$TREE.ref.tre" --gcf "$GENES" --cf-verbose --df-tree \
       -T 1 --prefix "$OUT/$TREE.gcf" --redo

echo "[$(date)] sCF (likelihood, --scfl 100) for the $TREE tree"
iqtree -s "$ALN" -p "$PART" -te "$OUT/$TREE.ref.tre" --scfl 100 --cf-verbose \
       -T "$THREADS" -seed 12345 --prefix "$OUT/$TREE.scf" --redo
echo "[$(date)] IQ-TREE done: $OUT/$TREE.gcf.cf.stat, $OUT/$TREE.scf.cf.stat"

# summarize once both trees are finished (whichever task finishes last does it)
if [ -s "$OUT/concat.scf.cf.stat" ] && [ -s "$OUT/astral.scf.cf.stat" ] \
   && [ -s "$OUT/concat.gcf.cf.stat" ] && [ -s "$OUT/astral.gcf.cf.stat" ]; then
    python "$TS/scripts/gcf_scf.py" summarize --out "$OUT"
fi
