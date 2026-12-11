#!/bin/bash
#SBATCH --job-name=blast
#SBATCH --output=logs/blast_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4gb
#SBATCH --time=01:00:00
#SBATCH --account=mcdaniel
#SBATCH --qos=mcdaniel-b

set -euo pipefail

module load ncbi_blast

BASE_DIR="/blue/mcdaniel/seyeonkim/w.pablo/find_sex_linked_genes"
QUERY_DIR="/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/output/probe_flank/supercontigs/concatenated_genes/genes"

ANDROGYNUM_GENOME="/blue/mcdaniel/seyeonkim/UVfinder/results_all_moss/00_renamed/S022_renamed.fasta"
TURGIDUM_GENOME="/blue/mcdaniel/seyeonkim/UVfinder/results_all_moss/00_renamed/S024_renamed.fasta"

BLAST_OUTPUT_DIR="${BASE_DIR}/output/probe_flank/blast_results"
UNGAPPED_QUERY_DIR="${BASE_DIR}/output/probe_flank/ungapped_queries"

MIN_PIDENT=60
MIN_BITSCORE_RATIO=0.5
OVERLAP_THRESHOLD=0.5

mkdir -p "$BLAST_OUTPUT_DIR" "$UNGAPPED_QUERY_DIR"

# ------------------------------------------------------------------
# 1. Check inputs and required programs
# ------------------------------------------------------------------
if [[ ! -d "$QUERY_DIR" ]]; then
    echo "ERROR: Query directory not found: $QUERY_DIR" >&2
    exit 1
fi

for genome in "$ANDROGYNUM_GENOME" "$TURGIDUM_GENOME"; do
    if [[ ! -s "$genome" ]]; then
        echo "ERROR: Genome file missing or empty: $genome" >&2
        exit 1
    fi
done

for program in python3 makeblastdb blastn; do
    if ! command -v "$program" >/dev/null 2>&1; then
        echo "ERROR: Required program not found: $program" >&2
        exit 1
    fi
done

python3 -c "import pandas"

# ------------------------------------------------------------------
# 2. Create ungapped queries without modifying original alignments
# ------------------------------------------------------------------
echo "[$(date)] Preparing ungapped query sequences"

python3 - "$QUERY_DIR" "$UNGAPPED_QUERY_DIR" <<'UNGAP_PY'
import sys
from pathlib import Path

input_dir = Path(sys.argv[1])
output_dir = Path(sys.argv[2])

files = sorted(input_dir.glob("*.fasta"))
if not files:
    sys.exit(f"ERROR: No .fasta files found in {input_dir}")


def write_record(dst, header, sequence):
    if header is None:
        return False

    seq = "".join(sequence).replace("-", "").replace(".", "")
    if not seq:
        return False

    dst.write(header + "\n")
    for start in range(0, len(seq), 80):
        dst.write(seq[start:start + 80] + "\n")
    return True


total_kept = 0

for infile in files:
    outfile = output_dir / infile.name
    kept = 0
    skipped = 0

    with infile.open() as src, outfile.open("w") as dst:
        header = None
        sequence = []

        for line_number, line in enumerate(src, start=1):
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    if write_record(dst, header, sequence):
                        kept += 1
                    else:
                        skipped += 1

                header = line
                sequence = []
            else:
                if header is None:
                    sys.exit(
                        f"ERROR: Sequence before FASTA header: "
                        f"{infile}, line {line_number}"
                    )
                sequence.append("".join(line.split()))

        if header is not None:
            if write_record(dst, header, sequence):
                kept += 1
            else:
                skipped += 1

    total_kept += kept

    if kept == 0:
        outfile.unlink()
        print(f"WARNING: {infile.name}: no nonempty sequences; excluded")
    else:
        print(f"{infile.name}: kept {kept}, skipped {skipped}")

if total_kept == 0:
    sys.exit("ERROR: No nonempty query sequences remain after gap removal")
UNGAP_PY

# ------------------------------------------------------------------
# 3. Filter each gene's BLAST results using UVfinder out_all logic
# ------------------------------------------------------------------
filter_blast_out_all() {
    local raw_file="$1"
    local filtered_file="$2"
    local chr11_file="$3"

    python3 - \
        "$raw_file" \
        "$filtered_file" \
        "$chr11_file" \
        "$MIN_PIDENT" \
        "$MIN_BITSCORE_RATIO" \
        "$OVERLAP_THRESHOLD" <<'FILTER_PY'
import sys
import re
from pathlib import Path

import pandas as pd

raw_file, filtered_file, chr11_file = sys.argv[1:4]
min_pident = float(sys.argv[4])
min_bitscore_ratio = float(sys.argv[5])
overlap_threshold = float(sys.argv[6])

cols = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore"
]
out_cols = cols + ["rank", "sex_tag"]


def parse_chrom_id(header):
    match = re.search(
        r"Chr(\d{1,2}|[a-zA-Z])$",
        str(header),
        re.IGNORECASE
    )
    return match.group(1).strip() if match else str(header)


def is_overlapping(start1, end1, start2, end2, threshold):
    # Intentionally use the same coordinate calculation as UVfinder.
    s1, e1 = sorted([int(start1), int(end1)])
    s2, e2 = sorted([int(start2), int(end2)])

    overlap_start = max(s1, s2)
    overlap_end = min(e1, e2)

    if overlap_end <= overlap_start:
        return False

    overlap_len = overlap_end - overlap_start
    len1 = e1 - s1
    len2 = e2 - s2

    return (
        (len1 > 0 and overlap_len / len1 > threshold)
        or (len2 > 0 and overlap_len / len2 > threshold)
    )


def save_results(rows):
    result = pd.DataFrame(rows, columns=out_cols)
    result.to_csv(filtered_file, sep="\t", index=False)

    chr11_mask = result["sseqid"].map(parse_chrom_id).eq("11")
    chr11_result = result.loc[chr11_mask]
    chr11_result.to_csv(chr11_file, sep="\t", index=False)

    print(
        f"{Path(raw_file).name}: "
        f"out_all={len(result)}, chr11={len(chr11_result)}"
    )


if not Path(raw_file).is_file() or Path(raw_file).stat().st_size == 0:
    save_results([])
    sys.exit(0)

df = pd.read_csv(
    raw_file,
    sep="\t",
    names=cols,
    usecols=range(12),
    dtype={"qseqid": str, "sseqid": str}
)

df["sstart"] = pd.to_numeric(df["sstart"], errors="coerce")
df["send"] = pd.to_numeric(df["send"], errors="coerce")
df = df.dropna(subset=["sstart", "send"])

# One input file = one gene.
# Compare bitscores across all query records within this gene.
df = df[df["pident"] >= min_pident].copy()

if not df.empty:
    max_bitscore = df["bitscore"].max()
    df = df[
        df["bitscore"] >= max_bitscore * min_bitscore_ratio
    ].copy()

if df.empty:
    save_results([])
    sys.exit(0)

df = df.sort_values(
    ["evalue", "bitscore"],
    ascending=[True, False]
)

saved_regions = []
valid_hits = []

for _, row in df.iterrows():
    chrom = row["sseqid"]
    start = int(row["sstart"])
    end = int(row["send"])

    redundant = any(
        chrom == saved_chrom
        and is_overlapping(
            start, end, saved_start, saved_end,
            overlap_threshold
        )
        for saved_chrom, saved_start, saved_end in saved_regions
    )

    if redundant:
        continue

    saved_regions.append((chrom, start, end))

    hit = row.to_dict()
    hit["rank"] = len(valid_hits) + 1

    # No sex_map supplied: U/V assignment remains unknown.
    # chr11 hits are identified separately using sseqid.
    hit["sex_tag"] = "N"

    valid_hits.append(hit)

# Match UVfinder's duplication-selection logic.
if len(valid_hits) <= 1:
    selected_hits = valid_hits
else:
    qseqid_counts = {}
    for hit in valid_hits:
        query = hit["qseqid"]
        qseqid_counts[query] = qseqid_counts.get(query, 0) + 1

    duplicated_queries = {
        query for query, count in qseqid_counts.items()
        if count > 1
    }

    if duplicated_queries:
        selected_hits = [
            hit for hit in valid_hits
            if hit["qseqid"] in duplicated_queries
            or hit["rank"] == 1
        ]
    else:
        selected_hits = [valid_hits[0]]

save_results(selected_hits)
FILTER_PY
}

# ------------------------------------------------------------------
# 4. Run BLAST and filtering separately for each genome
# ------------------------------------------------------------------
blast_against_genome() {
    local species="$1"
    local genome="$2"

    local db_dir="${BLAST_OUTPUT_DIR}/databases/${species}"
    local db_prefix="${db_dir}/${species}"
    local result_dir="${BLAST_OUTPUT_DIR}/${species}"

    local raw_dir="${result_dir}/raw"
    local filtered_dir="${result_dir}/out_all"
    local chr11_dir="${result_dir}/chr11"

    local query_file query_name raw_file filtered_file chr11_file
    local -a query_files

    mkdir -p "$db_dir" "$raw_dir" "$filtered_dir" "$chr11_dir"

    shopt -s nullglob
    query_files=()

    # Avoid using stale ungapped files from previous input sets.
    for query_file in "${QUERY_DIR}"/*.fasta; do
        query_name="$(basename "$query_file")"

        if [[ -s "${UNGAPPED_QUERY_DIR}/${query_name}" ]]; then
            query_files+=("${UNGAPPED_QUERY_DIR}/${query_name}")
        fi
    done

    if (( ${#query_files[@]} == 0 )); then
        echo "ERROR: No ungapped query files available" >&2
        return 1
    fi

    printf 'gene_id\n' > "${result_dir}/chr11_linked_genes.tsv"

    echo "[$(date)] Creating BLAST database: ${species}"

    makeblastdb \
        -in "$genome" \
        -dbtype nucl \
        -out "$db_prefix"

    for query_file in "${query_files[@]}"; do
        query_name="$(basename "$query_file" .fasta)"

        raw_file="${raw_dir}/${query_name}_vs_${species}.tsv"
        filtered_file="${filtered_dir}/${query_name}_vs_${species}.tsv"
        chr11_file="${chr11_dir}/${query_name}_vs_${species}.tsv"

        echo "[$(date)] BLAST: ${query_name} against ${species}"

        blastn \
            -query "$query_file" \
            -db "$db_prefix" \
            -num_threads "${SLURM_CPUS_PER_TASK:-4}" \
            -evalue 1e-10 \
            -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
            -out "$raw_file"

        filter_blast_out_all \
            "$raw_file" \
            "$filtered_file" \
            "$chr11_file"

        # Header + at least one data row indicates a retained chr11 hit.
        if [[ $(wc -l < "$chr11_file") -gt 1 ]]; then
            printf '%s\n' "${query_name%_supercontig}" \
                >> "${result_dir}/chr11_linked_genes.tsv"
        fi
    done

    echo "[$(date)] ${species}: chr11-linked genes = $((
        $(wc -l < "${result_dir}/chr11_linked_genes.tsv") - 1
    ))"
}

blast_against_genome "androgynum" "$ANDROGYNUM_GENOME"
blast_against_genome "turgidum" "$TURGIDUM_GENOME"

echo "[$(date)] All BLAST searches and filtering completed."