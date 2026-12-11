#!/bin/bash
#SBATCH --job-name=cladogram
#SBATCH --output=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/logs/cladogram_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=01:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# Cloudograms (gene trees faint + species tree bold; cloudogram.py) and plain rooted
# cladograms with support + concat vs ASTRAL comparison (cladogram.py). Figures are SVG.
set -euo pipefail
TS=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats
source /home/seyeonkim/miniconda3/etc/profile.d/conda.sh
conda activate R_env
python "$TS/scripts/cloudogram.py" --out "$TS/output/cloudogram"
python "$TS/scripts/cladogram.py"  --out "$TS/output/cladogram"
