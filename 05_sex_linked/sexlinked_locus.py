#!/usr/bin/env python3
"""Find one GoFlag locus in chosen genomes, keep only sex-linked hits, and extract them.

Two steps, run separately so the hit table can be checked before anything is extracted:

  search  : blastn -task blastn of GoFlag representative sequence(s) against each genome's
            BLAST DB (made by UVfinder), one row per hit region, with
              - chromosome / coordinates / identity / bitscore
              - on_sex_chr : hit lies on the sex chromosome UVfinder assigned to that genome
              - uvf_overlap: hit overlaps the copy UVfinder extracted for the same gene
            -> <out>/<name>.hits.tsv
  extract : for every genome, take the best sex-linked hit region (all queries' HSPs merged),
            cut it from the genome, orient it like the GoFlag sequences, and write
            GoFlag sequences (--keep-pattern) + genome copies to <out>/<name>.with_sexlinked.fasta
            (input for run_single_locus_tree.sh)

Example:
  module load ncbi_blast
  python sexlinked_locus.py search  --goflag L200.fas --queries P088_WE01 P088_WB02 \
         --genomes S017 S022 S024 S178 S119 S072 --gene G5892 --name L200 --out OUTDIR
  python sexlinked_locus.py extract --goflag L200.fas --keep-pattern "Aulacomnium|Mesochaete" \
         --name L200 --out OUTDIR
"""
import argparse
import csv
import os
import re
import subprocess
import sys

from Bio import SeqIO
from Bio.Seq import Seq

UVF = "/blue/mcdaniel/seyeonkim/UVfinder/results_all_moss"


def goflag_seqs(path, pattern=None):
    pat = re.compile(pattern) if pattern else None
    return [(r.id, str(r.seq).replace("-", "").upper()) for r in SeqIO.parse(path, "fasta")
            if pat is None or pat.search(r.description)]


def sex_table(uvf):
    out = {}
    with open(os.path.join(uvf, "02_sex_id", "all_samples_sex_assignment.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["sample_id"]] = r
    return out


def uvf_copies(uvf, sid, gene):
    """UVfinder's extracted copies: list of (contig, start, end, type)."""
    f = os.path.join(uvf, "05_extracted", sid, "All", f"{gene}.fasta")
    res = []
    if not os.path.exists(f):
        return res
    for line in open(f):
        if line.startswith(">"):
            m = re.search(r"orig:(\S+):(\d+)-(\d+)\([+-]\)", line)
            if m:
                a, b = int(m.group(2)), int(m.group(3))
                res.append((m.group(1), min(a, b), max(a, b), line.split()[0].split("_")[-1]))
    return res


def merge_regions(hits, gap=2000):
    """Group HSPs (contig, s, e, ...) into regions per contig."""
    hits = sorted(hits, key=lambda h: (h["contig"], h["lo"]))
    regions = []
    for h in hits:
        if regions and regions[-1]["contig"] == h["contig"] and h["lo"] <= regions[-1]["hi"] + gap:
            r = regions[-1]
            r["hi"] = max(r["hi"], h["hi"])
            r["hsps"].append(h)
        else:
            regions.append({"contig": h["contig"], "lo": h["lo"], "hi": h["hi"], "hsps": [h]})
    return regions


def do_search(a):
    os.makedirs(a.out, exist_ok=True)
    gof = dict(goflag_seqs(a.goflag))
    qfile = os.path.join(a.out, f"{a.name}.queries.fasta")
    with open(qfile, "w") as fh:
        for q in a.queries:
            hit = [k for k in gof if q in k]
            if len(hit) != 1:
                sys.exit(f"query '{q}' matches {len(hit)} GoFlag headers")
            fh.write(f">{hit[0]}\n{gof[hit[0]]}\n")
    sexes = sex_table(a.uvfinder)
    rows = []
    for sid in a.genomes:
        db = os.path.join(a.uvfinder, "01_blastdb", f"{sid}_renamed")
        out = subprocess.run(["blastn", "-task", "blastn", "-query", qfile, "-db", db, "-evalue", a.evalue,
                              "-max_target_seqs", "20", "-num_threads", str(a.threads),
                              "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore"],
                             capture_output=True, text=True, check=True).stdout
        hsps = []
        for ln in out.strip().split("\n"):
            if not ln:
                continue
            q, s, pid, ln_, qs, qe, ss, se, ev, bs = ln.split("\t")
            ss, se = int(ss), int(se)
            hsps.append({"query": q, "contig": s, "pident": float(pid), "len": int(ln_), "lo": min(ss, se),
                         "hi": max(ss, se), "strand": "+" if ss <= se else "-", "bits": float(bs)})
        sx = sexes.get(sid, {})
        sexchr = sx.get("sex_chromosome", "")
        copies = uvf_copies(a.uvfinder, sid, a.gene)
        for reg in merge_regions(hsps):
            best = {}
            for h in reg["hsps"]:
                b = best.setdefault(h["query"], {"bits": 0, "pid": 0, "alen": 0})
                b["bits"] += h["bits"]
                b["alen"] += h["len"]
                b["pid"] = max(b["pid"], h["pident"])
            strand = max(("+", "-"), key=lambda st: sum(h["bits"] for h in reg["hsps"] if h["strand"] == st))
            ov = [c[3] for c in copies if c[0] == reg["contig"] and c[1] <= reg["hi"] and c[2] >= reg["lo"]]
            row = {"genome": sid, "species": f"{sx.get('genus', '')} {sx.get('species', '')}",
                   "genome_sex": sx.get("sex", ""), "contig": reg["contig"].split(f"{sid}_No_")[-1],
                   "start": reg["lo"], "end": reg["hi"], "strand": strand,
                   "on_sex_chr": "yes" if reg["contig"] == sexchr else "no",
                   "uvf_overlap": ",".join(ov) if ov else "-"}
            for q in a.queries:
                key = next((k for k in best if q in k), None)
                b = best.get(key, {"bits": 0, "pid": 0, "alen": 0})
                row[f"{q}_bits"] = round(b["bits"], 1)
                row[f"{q}_maxpid"] = b["pid"]
                row[f"{q}_alnlen"] = b["alen"]
            row["_contig_full"] = reg["contig"]
            rows.append(row)
        print(f"[search] {sid}: {len(hsps)} HSPs in {len(merge_regions(hsps))} regions")
    rows.sort(key=lambda r: (r["genome"], -max(r[f"{q}_bits"] for q in a.queries)))
    cols = [c for c in rows[0] if not c.startswith("_")] + ["_contig_full"] if rows else []
    path = os.path.join(a.out, f"{a.name}.hits.tsv")
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"[search] wrote {path}")


def do_extract(a):
    path = os.path.join(a.out, f"{a.name}.hits.tsv")
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    bits_cols = [c for c in rows[0] if c.endswith("_bits")]
    best = {}
    for r in rows:
        if r["on_sex_chr"] != "yes":
            continue
        score = max(float(r[c]) for c in bits_cols)
        if score > best.get(r["genome"], (0, None))[0]:
            best[r["genome"]] = (score, r)
    gof = goflag_seqs(a.goflag, a.keep_pattern)
    out = os.path.join(a.out, f"{a.name}.with_sexlinked.fasta")
    with open(out, "w") as fh:
        for i, s in gof:
            fh.write(f">{i}\n{s}\n")
        for sid, (_, r) in sorted(best.items()):
            fa = os.path.join(a.uvfinder, "00_renamed", f"{sid}_renamed.fasta")
            reg = f"{r['_contig_full']}:{r['start']}-{r['end']}"
            idx = SeqIO.index(fa, "fasta")          # in-memory index; nothing is written to disk
            seq = str(idx[r["_contig_full"]].seq[int(r["start"]) - 1:int(r["end"])]).upper()
            idx.close()
            if r["strand"] == "-":
                seq = str(Seq(seq).reverse_complement())
            sexchr_type = {"U": "U", "V": "V"}.get(r["genome_sex"], "?")
            hid = f"GENOME_{r['species'].replace(' ', '_')}_{sid}_{sexchr_type}-linked_{r['contig']}"
            fh.write(f">{hid}\n{seq}\n")
            print(f"[extract] {sid}: {reg} ({r['strand']}), {len(seq)} bp")
    missing = [g for g in {r['genome'] for r in rows} if g not in best]
    if missing:
        print(f"[extract] no sex-linked hit (skipped): {', '.join(sorted(missing))}")
    print(f"[extract] wrote {out}: {len(gof)} GoFlag + {len(best)} genome sequences")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["search", "extract"])
    ap.add_argument("--goflag", required=True)
    ap.add_argument("--name", required=True, help="prefix for output files, e.g. L200")
    ap.add_argument("--out", required=True)
    ap.add_argument("--uvfinder", default=UVF)
    ap.add_argument("--queries", nargs="+", help="search: GoFlag sample IDs used as BLAST queries")
    ap.add_argument("--genomes", nargs="+", help="search: UVfinder genome IDs (Sxxx)")
    ap.add_argument("--gene", default="", help="search: UVfinder gene name for the overlap check")
    ap.add_argument("--evalue", default="1e-10")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--keep-pattern", default="", help="extract: GoFlag headers to include")
    a = ap.parse_args()
    do_search(a) if a.step == "search" else do_extract(a)


if __name__ == "__main__":
    main()
