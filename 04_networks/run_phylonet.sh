#!/bin/bash
#SBATCH --job-name=phylonet
#SBATCH --output=/blue/mcdaniel/seyeonkim/w.pablo/phylonet/logs/phylonet_%A_%a.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32gb
#SBATCH --time=96:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b
#
# Run one InferNetwork_MPL job per SLURM array task.
# The manifest (made by make_nexus.py) has a header line, then one job per line:
#   task_id  set  h  rep  seed  nexus  output
#
# Submit from anywhere (paths are absolute):
#   mkdir -p /blue/mcdaniel/seyeonkim/w.pablo/phylonet/logs
#   A=/blue/mcdaniel/seyeonkim/w.pablo/phylonet/output/aula_mesochaete
#   pilot : sbatch --array=1-3  run_phylonet.sh $A/nexus/jobs_pilot.tsv
#   main  : sbatch --array=1-36 run_phylonet.sh $A/nexus/jobs_main.tsv
# (array range = number of lines in the manifest minus the header;
#  make_nexus.py prints it)
#
# --cpus-per-task must equal the -pl value written by make_nexus.py (default 16).
# After the pilot, adjust --time / --mem here using:
#   sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,State

set -euo pipefail

BASE=/blue/mcdaniel/seyeonkim/w.pablo/phylonet
JAR=$BASE/bin/PhyloNet.jar
MANIFEST=${1:?usage: sbatch --array=1-36 run_phylonet.sh <jobs_*.tsv>}
TASK=${SLURM_ARRAY_TASK_ID:?must be submitted as an array job}

module load java/17

# --- pick this task's line from the manifest (skip header) --------------------
LINE=$(awk -F'\t' -v t="$TASK" 'NR>1 && $1==t' "$MANIFEST")
if [[ -z "$LINE" ]]; then
    echo "task $TASK not found in $MANIFEST" >&2
    exit 1
fi
IFS=$'\t' read -r _ SET H REP SEED NEXUS OUT <<< "$LINE"

# --- check -pl matches allocated CPUs -----------------------------------------
PL=$(grep -oE -- '-pl [0-9]+' "$NEXUS" | awk '{print $2}')
if [[ "$PL" != "${SLURM_CPUS_PER_TASK}" ]]; then
    echo "WARNING: -pl $PL in $NEXUS but --cpus-per-task=${SLURM_CPUS_PER_TASK}" >&2
fi

# --- skip if a finished result already exists (safe to resubmit) ---------------
if [[ -s "$OUT" ]] && grep -q "Total log probability" "$OUT"; then
    echo "[$(date)] $OUT already complete, skipping"
    exit 0
fi

mkdir -p "$(dirname "$OUT")"
TMP="${OUT}.running"

# --- private working directory per job ------------------------------------------
# InferNetwork_MPL writes every network it tries to ./logfile.txt and READS that
# file back at start-up ("previously tried networks"). If jobs share a working
# directory they reuse each other's scores (wrong data) and the file grows until
# Java runs out of memory. So each job runs in its own fresh directory.
WORK="${OUT%.out}.work"
rm -rf "$WORK"
mkdir -p "$WORK"
cd "$WORK"
echo "workdir: $WORK"

echo "[$(date)] task=$TASK set=$SET h=$H rep=$REP seed=$SEED"
echo "nexus : $NEXUS"
echo "output: $OUT"
echo "host  : $(hostname)  cpus=${SLURM_CPUS_PER_TASK}  mem=${SLURM_MEM_PER_NODE:-NA}MB"
java -version 2>&1 | head -1

START=$(date +%s)
# heap a bit below the SLURM memory limit (32 GB -> 28 GB)
STATUS=0
java -Xmx28g -jar "$JAR" "$NEXUS" > "$TMP" 2> "${OUT}.stderr" || STATUS=$?
END=$(date +%s)

if [[ $STATUS -eq 0 ]] && grep -q "Total log probability" "$TMP"; then
    mv "$TMP" "$OUT"
    [[ -s "${OUT}.stderr" ]] || rm -f "${OUT}.stderr"
    cd / && rm -rf "$WORK"          # PhyloNet's search log is not needed after success
    echo "[$(date)] done in $(( (END-START)/60 )) min -> $OUT"
else
    echo "[$(date)] FAILED (exit $STATUS) after $(( (END-START)/60 )) min; partial output: $TMP; workdir kept: $WORK" >&2
    exit 1
fi
