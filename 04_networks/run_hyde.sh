#!/bin/bash
#SBATCH --job-name=hyde
#SBATCH --output=/blue/mcdaniel/seyeonkim/w.pablo/phylonet/logs/hyde_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8gb
#SBATCH --time=12:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b
#
# HyDe hybridization test on the supermatrix (input from hyde_prep.py).
#   1. run_hyde.py        : species level, every (P1, Hybrid, P2) triple of the
#                           5 Aulacomnium species, outgroup = Mesochaete
#   2. individual_hyde.py : for the significant triples only, each sample of the
#                           putative hybrid species is tested separately
#                           (all samples hybrid = old hybrid species;
#                            only some = recent / partial introgression)
#
# Significance: Bonferroni over the 30 species-level tests
#   (C(5,3) = 10 species triples x 3 possible hybrids) -> p < 0.05/30
# Sites with missing or ambiguous bases are ignored (--ignore_amb_sites).
#
#   sbatch run_hyde.sh /blue/mcdaniel/seyeonkim/w.pablo/phylonet/output/aula_mesochaete

set -euo pipefail

ANALYSIS=${1:?usage: sbatch run_hyde.sh <analysis dir>}
D=$ANALYSIS/hyde
source "$D/hyde_params.txt"          # NIND NTAXA NSITES OUTGROUP
PCUT=$(python3 -c "print(0.05/30)")

module load hyde/0.4.3
cd "$D"
rm -f species-out.txt species-out-filtered.txt indiv-out.txt   # HyDe refuses to overwrite

echo "[$(date)] species-level HyDe  n=$NIND taxa=$NTAXA sites=$NSITES outgroup=$OUTGROUP p<$PCUT"
run_hyde.py -i hyde_input.phy -m hyde_map.txt -o "$OUTGROUP" \
    -n "$NIND" -t "$NTAXA" -s "$NSITES" -p "$PCUT" --ignore_amb_sites --prefix species

NSIG=$(( $(wc -l < species-out-filtered.txt) - 1 ))
echo "[$(date)] significant triples: $NSIG"

if [[ $NSIG -gt 0 ]]; then
    echo "[$(date)] individual-level HyDe on the significant triples"
    individual_hyde.py -i hyde_input.phy -m hyde_map.txt -o "$OUTGROUP" \
        -n "$NIND" -t "$NTAXA" -s "$NSITES" -tr species-out-filtered.txt \
        --ignore_amb_sites --prefix indiv
fi
echo "[$(date)] done"
