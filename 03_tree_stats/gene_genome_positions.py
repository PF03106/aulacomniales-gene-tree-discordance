#!/usr/bin/env python3
"""Genome position of every GoFlag gene in the turgidum (S024) and androgynum (S022) genomes,
joined with its quartet class (gene_quartet_class.tsv) -> input for plot_gene_quartet_chromomap.R

Positions come from the genome-hit headers of the locus files, e.g.
  >Aulacomnium_turgidum_genome probe=... contig=S024_No_Aulacomnium_turgidum_Chr11:2641627-2642800(-) ...
Loci are joined to genes with the supercontig trim_log.tsv (only loci used in the gene:
status kept / trimmed). One gene = one segment per genome and chromosome (min start - max end of
its loci); a gene whose loci fall on different chromosomes gets one segment per chromosome.

Output TSV: gene, genome, species, chrom, start, end, n_loci, class, f1, f2, f3
"""
import argparse
import csv
import os
import re

W = "/blue/mcdaniel/seyeonkim/w.pablo"
LOCUS_DIR = f"{W}/extract_goflag_from_genome/extracted_probe_sets/meso_aula_probe_flank"
TRIM_LOG = f"{W}/loci2genes/output/meso_aula_probe_flank/supercontigs/concatenated_genes/trim_log.tsv"
GENOMES = {"Aulacomnium_turgidum": "S024", "Aulacomnium_androgynum": "S022"}
HDR = re.compile(r"^>(Aulacomnium_\w+?)_genome .*contig=(\S+):(\d+)-(\d+)\(([+-])\)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--classes", default="../output/gene_quartet_map/gene_quartet_class.tsv")
    ap.add_argument("--out", default="../output/gene_quartet_map/gene_genome_positions.tsv")
    a = ap.parse_args()

    cls = {}
    with open(a.classes) as fh:
        for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
            cls[r["gene"]] = r

    locus2gene = {}
    with open(TRIM_LOG) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["status"] in ("kept", "trimmed"):
                locus2gene[r["locus"]] = r["gene"]

    seg = {}   # (gene, species, chrom) -> [start, end, n_loci]
    for locus, gene in locus2gene.items():
        path = os.path.join(LOCUS_DIR, f"{locus}.fas")
        if not os.path.exists(path):
            continue
        for ln in open(path):
            m = HDR.match(ln)
            if not m or m.group(1) not in GENOMES:
                continue
            sp, contig, s, e = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
            k = (gene, sp, contig)
            if k in seg:
                seg[k][0] = min(seg[k][0], s)
                seg[k][1] = max(seg[k][1], e)
                seg[k][2] += 1
            else:
                seg[k] = [s, e, 1]

    cols = ["gene", "genome", "species", "chrom", "start", "end", "n_loci", "class", "f1", "f2", "f3"]
    rows = []
    for (gene, sp, contig), (s, e, n) in seg.items():
        c = cls.get(gene, {})
        rows.append([gene, GENOMES[sp], sp, contig, s, e, n, c.get("class", "not_in_trees"),
                     c.get("f1", "NA"), c.get("f2", "NA"), c.get("f3", "NA")])
    rows.sort(key=lambda r: (r[1], int(re.search(r"(\d+)$", r[3]).group(1)) if re.search(r"Chr(\d+)$", r[3]) else 999, r[4]))
    with open(a.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    print(f"[positions] wrote {a.out}")
    for sp, sid in GENOMES.items():
        rs = [r for r in rows if r[1] == sid]
        genes = {r[0] for r in rs}
        split = sorted(g for g in genes if sum(r[0] == g for r in rs) > 1)
        print(f"  {sid} {sp}: {len(genes)} genes in {len(rs)} segments; "
              f"on >1 chromosome: {', '.join(split) if split else 'none'}")
    nohit = sorted(set(cls) - {r[0] for r in rows})
    print(f"  genes with no hit in either genome: {', '.join(nohit) if nohit else 'none'}")


if __name__ == "__main__":
    main()
