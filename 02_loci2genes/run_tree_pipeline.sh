#!/bin/bash
# Submit the tree steps for output/meso_aula_probe_flank with SLURM dependencies:
#   1) trimAl                       (trim_iqtree.sh trim)
#   2) gene trees  } both start only after 1) succeeded,
#   3) concat tree }  and then run at the same time
#   4) wASTRAL                      (after 2) succeeded)
#
# Usage (from anywhere):  bash /blue/mcdaniel/seyeonkim/w.pablo/loci2genes/scripts/run_tree_pipeline.sh

set -euo pipefail
cd /blue/mcdaniel/seyeonkim/w.pablo/loci2genes

TRIM_JOB=$(sbatch --parsable --job-name=trimal --time=01:00:00 --cpus-per-task=1 scripts/trim_iqtree.sh trim)
TREE_JOB=$(sbatch --parsable --dependency=afterok:"$TRIM_JOB" scripts/trim_iqtree.sh trees)
CONCAT_JOB=$(sbatch --parsable --dependency=afterok:"$TRIM_JOB" scripts/concat_iqtree.sh)
ASTRAL_JOB=$(sbatch --parsable --dependency=afterok:"$TREE_JOB" scripts/wastral.sh)

echo "trimAl      : $TRIM_JOB"
echo "gene trees  : $TREE_JOB   (after $TRIM_JOB)"
echo "concat tree : $CONCAT_JOB   (after $TRIM_JOB)"
echo "wASTRAL     : $ASTRAL_JOB   (after $TREE_JOB)"
echo "Check with: squeue -u $USER"
