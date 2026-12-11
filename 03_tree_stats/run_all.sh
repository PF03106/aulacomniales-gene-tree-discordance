#!/bin/bash
# Submit the tree_stats analyses at the same time (independent SLURM jobs):
#   gCF/sCF          : run_gcf_scf.sh          (IQ-TREE 3, array of 2: concat + ASTRAL tree)
#   PhyParts         : run_phyparts.sh         (phyparts.py; PhyParts jar cross-check)
#   cloudogram       : run_cladogram.sh        (cloudogram.py + cladogram.py)
#   ASTRAL quartets  : run_astral_quartets.sh  (astral_quartets.py, wASTRAL scoring)
#   ASTRAL figure    : run_figure.sh           (figure_astral.py; waits for gCF/sCF + quartets)
# Outputs (SVG figures + TSV tables):
#   /blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/{gcf_scf,phyparts,cloudogram,cladogram,astral_quartets,figure}
# Extra figure formats: export TREE_STATS_FORMATS=svg,png before running.
#
# Usage (from anywhere):  bash /blue/mcdaniel/seyeonkim/w.pablo/tree_stats/scripts/run_all.sh
set -euo pipefail
S=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/scripts
mkdir -p /blue/mcdaniel/seyeonkim/w.pablo/tree_stats/logs

GCF=$(sbatch --parsable "$S/run_gcf_scf.sh")
PP=$(sbatch --parsable "$S/run_phyparts.sh")
CL=$(sbatch --parsable "$S/run_cladogram.sh")
AQ=$(sbatch --parsable "$S/run_astral_quartets.sh")
FIG=$(sbatch --parsable --dependency=afterok:"$GCF":"$AQ" "$S/run_figure.sh")

echo "gCF/sCF         : $GCF  (array 0=concat, 1=astral)"
echo "PhyParts        : $PP"
echo "cloudogram      : $CL"
echo "ASTRAL quartets : $AQ"
echo "ASTRAL figure   : $FIG  (after $GCF and $AQ)"
echo "Logs: /blue/mcdaniel/seyeonkim/w.pablo/tree_stats/logs   Check: squeue -u $USER"
