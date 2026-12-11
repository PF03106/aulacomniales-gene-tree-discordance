#!/bin/bash
#SBATCH --job-name=fig_astral
#SBATCH --output=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/logs/figure_astral_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=00:30:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# Two aligned SVG panels: ASTRAL quartet pies + node values (left), mirrored cloudogram with
# a highlighted gene (right). Needs astral_quartets + gcf_scf outputs (run_all.sh waits for them).
# Different highlighted gene:  sbatch --export=ALL,HIGHLIGHT=L1234 run_figure.sh
set -euo pipefail
TS=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats
source /home/seyeonkim/miniconda3/etc/profile.d/conda.sh
conda activate R_env
python "$TS/scripts/figure_astral.py" --out "$TS/output/figure" --highlight "${HIGHLIGHT:-L5892}"
