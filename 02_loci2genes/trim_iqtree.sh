#!/bin/bash
#SBATCH --job-name=trim_genetrees
#SBATCH --output=logs/trim_genetrees_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb
#SBATCH --time=04:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

# trimAl gap filtering + per-gene IQ-TREE trees for the gene supercontigs.
#
# Usage:  sbatch scripts/trim_iqtree.sh [trim|trees|all]      (default: all)
#   trim  : only trimAl  (fast; run this BEFORE concat_iqtree.sh starts)
#   trees : only gene trees (needs the trimmed alignments)
#   all   : both, in order
# scripts/run_tree_pipeline.sh submits trim -> (trees + concat) with SLURM dependencies.
#
# Both steps skip outputs that already exist, so a resubmission resumes the run
# and never rewrites trimmed files that concat_iqtree.sh may be reading.

set -euo pipefail

MODE="${1:-all}"
case "$MODE" in trim|trees|all) ;; *) echo "Unknown mode: $MODE (use trim|trees|all)"; exit 1 ;; esac

BASE_DIR="/blue/mcdaniel/seyeonkim/w.pablo/loci2genes"
# RUN_DIR can be overridden from the environment (e.g. for a test run)
RUN_DIR="${RUN_DIR:-${BASE_DIR}/output/meso_aula_probe_flank}"
INPUT_DIR="${RUN_DIR}/supercontigs/concatenated_genes/genes"
TRIM_OUTPUT_DIR="${RUN_DIR}/trimmed_genes"
IQTREE_OUTPUT_DIR="${RUN_DIR}/iqtree_results"
MIN_SEQS=4            # gene trees need >= 4 non-empty sequences to be informative
THREADS="${SLURM_CPUS_PER_TASK:-4}"

cd "$BASE_DIR"
mkdir -p "$TRIM_OUTPUT_DIR" "$IQTREE_OUTPUT_DIR" logs

######################################################################################
# Step 1: trimAl
######################################################################################
run_trim() {
    module load trimal
    echo "[$(date)] Starting trimAl gap filtering: $INPUT_DIR"
    local n_new=0 n_skip=0
    for fasta in "$INPUT_DIR"/*.fasta; do
        base=$(basename "$fasta" .fasta)
        out="$TRIM_OUTPUT_DIR/${base}_trim.fasta"
        if [ -s "$out" ]; then n_skip=$((n_skip + 1)); continue; fi

        # -gt 0.2: keep columns with gaps in at most 80% of the sequences
        # Write to a temp file and rename, so readers never see a half-written file
        if trimal -in "$fasta" -out "$out.tmp" -gt 0.2 && [ -s "$out.tmp" ]; then
            mv "$out.tmp" "$out"
            n_new=$((n_new + 1))
        else
            rm -f "$out.tmp"
            echo "WARNING: trimAl failed or produced an empty alignment for $base"
        fi
    done
    local n_in n_out
    n_in=$(find "$INPUT_DIR" -maxdepth 1 -name "*.fasta" | wc -l)
    n_out=$(find "$TRIM_OUTPUT_DIR" -maxdepth 1 -name "*_trim.fasta" | wc -l)
    echo "[$(date)] trimAl done: $n_new new, $n_skip already present, $n_out / $n_in genes trimmed -> $TRIM_OUTPUT_DIR"
}

######################################################################################
# Step 2: IQ-TREE gene trees (one IQ-TREE per gene, $THREADS genes in parallel)
######################################################################################
run_one_tree() {
    local aln="$1"
    local base
    base=$(basename "$aln" .fasta)          # e.g. L4519_supercontig_trim
    if [ -s "$IQTREE_OUTPUT_DIR/${base}.treefile" ]; then
        echo "skip (exists): $base"
        return 0
    fi
    # count sequences that are not entirely gaps after trimming
    local n
    n=$(awk '/^>/{if(s~/[^-]/)c++; s=""; next}{s=s$0} END{if(s~/[^-]/)c++; print c+0}' "$aln")
    if [ "$n" -lt "$MIN_SEQS" ]; then
        echo "skip (only $n non-empty sequences): $base"
        return 0
    fi
    # -st DNA : many ambiguity codes (e.g. L6036) otherwise make IQ-TREE fail type detection
    # -m MFP  : ModelFinder Plus;  -B 1000 : ultrafast bootstrap;  -T 1 : genes run in parallel instead
    if iqtree -s "$aln" -st DNA -m MFP -B 1000 -T 1 -pre "$IQTREE_OUTPUT_DIR/$base" --quiet; then
        echo "done: $base"
    else
        echo "WARNING: IQ-TREE failed for $base (see $IQTREE_OUTPUT_DIR/${base}.log)"
    fi
}

run_trees() {
    module load iq-tree
    local n_aln
    n_aln=$(find "$TRIM_OUTPUT_DIR" -maxdepth 1 -name "*_trim.fasta" | wc -l)
    if [ "$n_aln" -eq 0 ]; then echo "No trimmed alignments in $TRIM_OUTPUT_DIR; run the trim step first."; exit 1; fi
    echo "[$(date)] Starting IQ-TREE for $n_aln genes with $THREADS in parallel..."
    export -f run_one_tree
    export IQTREE_OUTPUT_DIR MIN_SEQS
    find "$TRIM_OUTPUT_DIR" -maxdepth 1 -name "*_trim.fasta" | sort | xargs -P "$THREADS" -I{} bash -c 'run_one_tree "$1"' _ {}
    echo "[$(date)] Gene trees: $(find "$IQTREE_OUTPUT_DIR" -maxdepth 1 -name "*.treefile" | wc -l) treefiles in $IQTREE_OUTPUT_DIR"
}

if [ "$MODE" = "trim" ] || [ "$MODE" = "all" ]; then run_trim; fi
if [ "$MODE" = "trees" ] || [ "$MODE" = "all" ]; then run_trees; fi
