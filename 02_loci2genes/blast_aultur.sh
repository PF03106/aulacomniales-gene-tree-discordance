#!/bin/bash
#SBATCH --job-name=blast_aultur
#SBATCH --output=logs/blast_aultur_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4gb
#SBATCH --time=01:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

module load ncbi_blast
source /home/seyeonkim/miniconda3/etc/profile.d/conda.sh
conda activate R_env

GENOME_FILE="/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/inputs/aultur_renamed.fa"
# LOCI_DIR, BLAST_OUT and QUERY_FILE can be set from outside (see run_full_probe_flank.sh)
LOCI_DIR="${LOCI_DIR:-/blue/mcdaniel/seyeonkim/w.pablo/extract_goflag_from_genome/extracted_probe_sets/probe_only}"
OUTPUT_DIR="/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/output/test_blast_aultur"
QUERY_FILE="${QUERY_FILE:-${OUTPUT_DIR}/aultur_rep_queries.fasta}"
BLAST_OUT="${BLAST_OUT:-${OUTPUT_DIR}/aultur_probe_only_rep_blast_results.tsv}"

mkdir -p "$OUTPUT_DIR"
mkdir -p logs

echo "1. Checking / building the BLAST database..."
if [ ! -f "${GENOME_FILE}.nhr" ]; then
    makeblastdb -in "$GENOME_FILE" -dbtype nucl -out "$GENOME_FILE"
fi

echo "2. Making the queries"
if [ -f "${QUERY_FILE}" ]; then
    rm -f "$QUERY_FILE"
fi
python /blue/mcdaniel/seyeonkim/w.pablo/loci2genes/scripts/01_extract_query.py "${LOCI_DIR}" "${QUERY_FILE}"

echo "3. Running BLAST with one representative query per locus..."
blastn -db "$GENOME_FILE" \
       -query "$QUERY_FILE" \
       -out "$BLAST_OUT" \
       -outfmt "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore" \
       -num_threads 4

echo "4. Computing overlaps / distances between loci..."
cat << 'EOF' > "${OUTPUT_DIR}/calculate_overlap.py"
import pandas as pd
import sys

blast_file = sys.argv[1]
cols = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
try:
    df = pd.read_csv(blast_file, sep="\t", names=cols)
except FileNotFoundError:
    print("BLAST output not found.")
    sys.exit(1)

# Parse the locus ID (split on underscore if needed)
df["locus_id"] = df["qseqid"].apply(lambda x: str(x).split("_")[0])
df["g_start"] = df[["sstart", "send"]].min(axis=1)
df["g_end"] = df[["sstart", "send"]].max(axis=1)

# Best hit of each locus
best_hits = df.sort_values(["locus_id", "bitscore"], ascending=[True, False]).drop_duplicates("locus_id")
best_hits = best_hits.sort_values(["sseqid", "g_start"]).reset_index(drop=True)

results = []
for i in range(len(best_hits) - 1):
    curr = best_hits.iloc[i]
    nxt = best_hits.iloc[i+1]
    
    if curr["sseqid"] == nxt["sseqid"]:
        dist = nxt["g_start"] - curr["g_end"] - 1
        
        if dist < 50000:
            status = "OVERLAP" if dist < 0 else "GAP"
            results.append({
                "chrom": curr["sseqid"],
                "locus_1": curr["locus_id"],
                "locus_2": nxt["locus_id"],
                "distance_bp": dist,
                "status": status
            })

res_df = pd.DataFrame(results)
out_tsv = blast_file.replace("_results.tsv", "_distance_distribution.tsv")
res_df.to_csv(out_tsv, sep="\t", index=False)

print("\n=== Distance Distribution Summary ===")
print(f"Total adjacent locus pairs evaluated: {len(res_df)}")
if not res_df.empty:
    print("\n[Status Counts]")
    print(res_df["status"].value_counts().to_string())
    
    overlaps = res_df[res_df["status"] == "OVERLAP"]
    if not overlaps.empty:
        print("\n[Overlapping Pairs Detail (Sorted by magnitude)]")
        print(overlaps.sort_values("distance_bp").to_string(index=False))
else:
    print("No adjacent loci found within 50kb.")
EOF

python "${OUTPUT_DIR}/calculate_overlap.py" "$BLAST_OUT"
echo "Done."