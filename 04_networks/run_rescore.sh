#!/bin/bash
#SBATCH --job-name=rescore
#SBATCH --output=/blue/mcdaniel/seyeonkim/w.pablo/phylonet/logs/rescore_%A_%a.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8gb
#SBATCH --time=02:00:00   # test: 11 networks x 208 trees took ~4 min
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b
#
# Full-likelihood re-scoring of candidate networks (CalGTProb -o), one
# subsample (one allele per species) per array task.
# Manifest made by rescore_prep.py:
#   task_id  set  sub  seed  n_trees  nexus  output
#
#   A=/blue/mcdaniel/seyeonkim/w.pablo/phylonet/output/aula_mesochaete
#   sbatch --array=1-30 run_rescore.sh $A/rescore/jobs_rescore.tsv

set -euo pipefail

BASE=/blue/mcdaniel/seyeonkim/w.pablo/phylonet
JAR=$BASE/bin/PhyloNet.jar
MANIFEST=${1:?usage: sbatch --array=1-N run_rescore.sh <jobs_rescore.tsv>}
TASK=${SLURM_ARRAY_TASK_ID:?must be submitted as an array job}

module load java/17

LINE=$(awk -F'\t' -v t="$TASK" 'NR>1 && $1==t' "$MANIFEST")
[[ -n "$LINE" ]] || { echo "task $TASK not found in $MANIFEST" >&2; exit 1; }
IFS=$'\t' read -r _ SET SUB SEED NTREES NEXUS OUT <<< "$LINE"

# number of CalGTProb commands = number of results expected
NCMD=$(grep -c '^CalGTProb' "$NEXUS")

if [[ -s "$OUT" ]] && [[ $(grep -c 'Total log probability' "$OUT") -eq $NCMD ]]; then
    echo "[$(date)] $OUT already complete, skipping"
    exit 0
fi

# private working directory (PhyloNet may write files to the cwd)
WORK="${OUT%.out}.work"
rm -rf "$WORK"; mkdir -p "$WORK"; cd "$WORK"
TMP="${OUT}.running"

echo "[$(date)] task=$TASK set=$SET sub=$SUB n_trees=$NTREES networks=$NCMD"
echo "nexus : $NEXUS"
echo "host  : $(hostname)"

START=$(date +%s)
STATUS=0
java -Xmx6g -jar "$JAR" "$NEXUS" > "$TMP" 2> "${OUT}.stderr" || STATUS=$?
END=$(date +%s)

NDONE=$(grep -c 'Total log probability' "$TMP" || true)
if [[ $STATUS -eq 0 && $NDONE -eq $NCMD ]]; then
    mv "$TMP" "$OUT"
    [[ -s "${OUT}.stderr" ]] || rm -f "${OUT}.stderr"
    cd / && rm -rf "$WORK"
    echo "[$(date)] done in $(( (END-START)/60 )) min -> $OUT"
else
    echo "[$(date)] FAILED (exit $STATUS, $NDONE/$NCMD networks) after $(( (END-START)/60 )) min; see $TMP" >&2
    exit 1
fi
