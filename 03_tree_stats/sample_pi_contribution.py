#!/usr/bin/env python3
"""Per-sample view of within-species diversity (haploid samples have no pi of their own).

For every sample, from the pairwise table made by within_species_pi.py (L5892 already excluded):
  mean_distance   mean p-distance to the other samples of its species, pooled as
                  sum(differences) / sum(compared sites) over the pairs that include the sample
  pi_without      pi of the species recomputed without this sample (leave-one-out), same pooling
  change          pi_without - pi_all (negative: the sample raises the species' pi)
  pct_change      change / pi_all * 100

Output: output/within_species_pi/sample_pi_contribution.tsv
Usage: python sample_pi_contribution.py
"""
import csv
import os
import re
from collections import defaultdict

D = "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/within_species_pi"
SPECIES = ["heterostichum", "androgynum", "palustre", "turgidum", "acuminatum"]


def short(name):
    if "genome" in name:
        return "genome"
    return re.search(r"(P\d+_W[A-H]\d+)", name).group(1)


def pooled(pairs):
    d = sum(p[2] for p in pairs)
    c = sum(p[3] for p in pairs)
    return d / c if c else float("nan")


def main():
    pairs = defaultdict(list)          # species -> [(s1, s2, differences, sites)]
    for r in csv.DictReader(open(os.path.join(D, "pi_per_pair.tsv")), delimiter="\t"):
        pairs[r["species"]].append((short(r["sample1"]), short(r["sample2"]),
                                    int(r["differences"]), int(r["sites_compared"])))
    rows = []
    for sp in SPECIES:
        P = pairs[sp]
        samples = sorted({s for p in P for s in p[:2]})
        pi_all = pooled(P)
        for s in samples:
            with_s = [p for p in P if s in p[:2]]
            without = [p for p in P if s not in p[:2]]
            pi_wo = pooled(without) if without else float("nan")
            rows.append([sp, s, len(samples), pooled(with_s), pi_all, pi_wo, pi_wo - pi_all,
                         (pi_wo - pi_all) / pi_all * 100])
    out = os.path.join(D, "sample_pi_contribution.tsv")
    with open(out, "w") as fh:
        fh.write("species\tsample\tn_samples\tmean_distance\tpi_all\tpi_without\tchange\tpct_change\n")
        for r in rows:
            fh.write("\t".join(f"{v:.5f}" if isinstance(v, float) else str(v) for v in r) + "\n")
    print("wrote", out)


if __name__ == "__main__":
    main()
