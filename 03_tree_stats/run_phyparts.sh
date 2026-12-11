#!/bin/bash
#SBATCH --job-name=phyparts
#SBATCH --output=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/logs/phyparts_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=02:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# PhyParts-style concordance/conflict (phyparts.py) for the concat and ASTRAL trees at
# gene-tree UFBoot cutoffs 0 / 50 / 95. If the PhyParts jar exists in tree_stats/bin it is
# also run (java from phyparts_env) and compared with the Python counts.
set -euo pipefail
TS=/blue/mcdaniel/seyeonkim/w.pablo/tree_stats
source /home/seyeonkim/miniconda3/etc/profile.d/conda.sh
conda activate R_env
python "$TS/scripts/phyparts.py" --out "$TS/output/phyparts" --cutoffs 0 50 95 \
       --java /blue/mcdaniel/seyeonkim/.conda/envs/phyparts_env/bin/java
