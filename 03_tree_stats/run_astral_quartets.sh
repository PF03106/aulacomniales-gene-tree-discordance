#!/bin/bash
#SBATCH --job-name=astral_q
#SBATCH --output=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/logs/astral_quartets_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4gb
#SBATCH --time=01:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# ASTRAL quartet-support (q1/q2/q3) pie charts on the ASTRAL tree (astral_quartets.py).
set -euo pipefail
TS=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats
module load aster/1.22
source /home/seyeonkim/miniconda3/etc/profile.d/conda.sh
conda activate R_env
python "$TS/scripts/astral_quartets.py" --out "$TS/output/astral_quartets"
