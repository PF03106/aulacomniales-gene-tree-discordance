#!/usr/bin/env python3
"""Table + dot plot of within-species nucleotide diversity (from within_species_pi.py outputs).
Outputs (in output/within_species_pi/):
  pi_table.tsv   one row per species (sample set: all samples, incl. genome assemblies)
  pi_dotplot.svg pairwise p-distances (small dots) + pooled pi with 95% locus-bootstrap CI
Usage (conda activate R_env): python pi_table_plot.py
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/within_species_pi"
ORDER = ["heterostichum", "androgynum", "palustre", "turgidum", "acuminatum"]
STRATEGY = {  # edit here if the classification changes
    "heterostichum": "autoicous",
    "androgynum": "dioicous; gemmae abundant",
    "palustre": "dioicous; gemmae occasional",
    "turgidum": "dioicous",
    "acuminatum": "dioicous",
}
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "svg.fonttype": "none"})  # editable text in SVG

summ = pd.read_csv(f"{D}/pi_summary.tsv", sep="\t")
pairs = pd.read_csv(f"{D}/pi_per_pair.tsv", sep="\t")
pairs["genome_pair"] = pairs.sample1.str.contains("genome") | pairs.sample2.str.contains("genome")
w, ng = summ[summ.sample_set == "with_genome"].set_index("species"), summ[summ.sample_set == "no_genome"].set_index("species")

f = lambda v: f"{v:.4f}"
rows = []
for sp in ORDER:
    r, p = w.loc[sp], pairs[pairs.species == sp].p_distance
    rows.append({
        "species": f"Aulacomnium {sp}", "reproductive_strategy": STRATEGY[sp], "n_samples": int(r.n),
        "pi": f(r.pi_all), "pi_95CI": f"{f(r.pi_all_lo95)}–{f(r.pi_all_hi95)}",
        "pi_k3": f(r.pi_k3), "pi_k3_95CI": f"{f(r.pi_k3_lo95)}–{f(r.pi_k3_hi95)}",
        "pairwise_p_distance_range": f"{f(p.min())}–{f(p.max())}",
        "n_samples_without_genome": int(ng.loc[sp].n), "pi_without_genome": f(ng.loc[sp].pi_all),
    })
pd.DataFrame(rows).to_csv(f"{D}/pi_table.tsv", sep="\t", index=False)

fig, ax = plt.subplots(figsize=(5.4, 3.0))
rng = np.random.default_rng(1)
for x, sp in enumerate(ORDER):
    p = pairs[pairs.species == sp]
    jit = x - 0.28 + rng.uniform(-0.07, 0.07, len(p))
    for g, mk in ((False, dict(facecolor="#9a9a9a", edgecolor="none")), (True, dict(facecolor="white", edgecolor="#7a7a7a"))):
        s = p.genome_pair == g
        ax.scatter(jit[s], p.p_distance[s], s=9, linewidth=0.6, zorder=2, **mk)
    r = w.loc[sp]
    ax.errorbar(x + 0.08, r.pi_all, yerr=[[r.pi_all - r.pi_all_lo95], [r.pi_all_hi95 - r.pi_all]],
                fmt="o", color="black", ms=4.5, elinewidth=1, capsize=2.5, zorder=3)
ax.set_xticks(range(len(ORDER)))
ax.set_xticklabels([f"A. {sp}" for sp in ORDER], style="italic", fontsize=7.5)
for x, sp in enumerate(ORDER):  # sample size, upright, under each species name
    ax.annotate(f"n = {int(w.loc[sp].n)}", xy=(x, 0), xycoords=("data", "axes fraction"),
                xytext=(0, -19), textcoords="offset points", ha="center", va="top", fontsize=7)
ax.set_ylabel("Pairwise p-distance / π")
ax.set_ylim(0, 0.015)
ax.spines[["top", "right"]].set_visible(False)
ax.scatter([], [], s=9, c="#9a9a9a", label="specimen pair")
ax.scatter([], [], s=9, facecolor="white", edgecolor="#7a7a7a", linewidth=0.6, label="pair incl. genome assembly")
ax.errorbar([], [], yerr=[], fmt="o", color="black", ms=4.5, label="π (95% CI)")
ax.legend(frameon=False, fontsize=6.5, loc="upper right", handletextpad=0.3)
fig.tight_layout()
fig.savefig(f"{D}/pi_dotplot.svg")
fig.savefig(f"{D}/pi_dotplot.png", dpi=200)
print(pd.DataFrame(rows).to_string(index=False))
