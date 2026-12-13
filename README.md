# Aulacomniales phylogenomics

Analysis code for the GoFlag phylogenomic study of the moss order Aulacomniales: species trees, gene tree discordance, gene flow tests,
genetic diversity and divergence, and sex-linked loci.

> **Status:** manuscript in preparation. Citation and data DOIs will be added on publication.
>
> Summary of this analysis is available [here](REPORT.md).

## Layout

| Folder | Step |
|---|---|
| `01_extract_goflag/` | Find GoFlag loci in genome assemblies and add the genome copies to the locus files |
| `02_loci2genes/` | Place loci on the *A. turgidum* genome, join loci into gene supercontigs, build gene trees, the concatenated tree and the ASTRAL species tree |
| `03_tree_stats/` | Discordance and population-genetic analyses on the trees and alignments |
| `04_networks/` | Phylogenetic networks (PhyloNet InferNetwork_MPL, full-likelihood re-scoring) and HyDe |
| `05_sex_linked/` | Search for GoFlag loci on the U/V sex chromosomes and gene trees with the genome gametologs |
| `envs/` | Conda environments |

Each script starts with a header that describes its input, method and output.

## Workflow

### 1. GoFlag loci from genomes (`01_extract_goflag/`)

- `extract_goflag_from_genome.sh` / `.py`: BLAST the GoFlag loci against each genome in
  `input_genome_list_full_flank.tsv` and append the best-hit region to each locus file.
- `extract_meso_aula.py`: keep only *Mesochaete* and *Aulacomnium* sequences (the dataset used for
  the within-genus analyses).
- `check_duplicate_headers.py`: check that no sample appears twice in a locus file.

### 2. Loci to genes and trees (`02_loci2genes/`)

- `run_full_probe_flank.sh`: runs the three steps below in order (`extract`, `blast`, `super`).
  - `blast_aultur.sh` + `01_extract_query.py`: place one representative sequence per locus on the
    *A. turgidum* genome; `rescue_unplaced_loci.py` retries unplaced loci with every sample.
  - `construct_supercontigs.sh` + `04_build_supercontigs.py`: align each locus (MAFFT), trim the
    overlap between neighbouring loci and join the loci of each gene (gene membership from
    Breinholt et al. 2021).
- `run_tree_pipeline.sh`: submits trimAl, gene trees (IQ-TREE), the concatenated tree
  (`concat_iqtree.sh`, `05_concat.py`) and the weighted ASTRAL species tree (`wastral.sh`) with
  SLURM dependencies.

### 3. Tree and diversity statistics (`03_tree_stats/`)

`prep_trees.py` makes the rooted trees used by the other scripts; `treeutil.py` and `common.py`
are shared helpers. `run_all.sh` submits the first group of analyses.

| Analysis | Scripts |
|---|---|
| gCF / sCF | `run_gcf_scf.sh`, `gcf_scf.py` |
| PhyParts-style concordance | `run_phyparts.sh`, `phyparts.py` |
| ASTRAL quartet support (q1/q2/q3, CU) | `run_astral_quartets.sh`, `astral_quartets.py`, `figure_astral.py`, `run_figure.sh` |
| Quartet support after collapsing weak gene-tree branches | `collapse_gene_trees.py`, `astral_collapse_summary.py`, `astral_collapse_plot.py` |
| Cloudogram and cladograms | `run_cladogram.sh`, `cloudogram.py`, `cladogram.py` |
| Quartet class of each gene and its position on the chromosomes | `gene_quartet_class.py`, `gene_genome_positions.py`, `gene_quartet_clustering.py`, `gene_quartet_karyotype.py`, `gene_quartet_links.py`, `plot_gene_quartet_chromomap.R` |
| Within-species diversity (π) | `within_species_pi.py`, `within_species_pi_pegas.R` (cross-check), `pi_table_plot.py`, `sample_pi_contribution.py` |
| π, Dxy, Da, Fst | `divergence_stats.py`, `divergence_plots.py` |
| RND and its clustering along the chromosomes | `rnd_permutation.py` |
| Genealogical sorting index (gsi) | `gsi.py`, `gsi_plots.py` |
| Single-locus gene tree | `run_single_locus_tree.sh` |

### 4. Networks and hybridization (`04_networks/`)

`prep_genetrees.py` → `make_nexus.py` → `run_phylonet.sh` (InferNetwork_MPL) →
`collect_candidates.py` → `rescore_prep.py` → `run_rescore.sh` (CalGTProb) → `rescore_summary.py`.
HyDe: `hyde_prep.py` → `run_hyde.sh`. `netutils.py` holds shared helpers.

### 5. Sex-linked loci (`05_sex_linked/`)

- `find_sex_linked_genes.sh`: BLAST gene supercontigs against the *A. androgynum* and
  *A. turgidum* genomes and record the chromosome of each hit, to find genes on the U/V sex
  chromosomes.
- `sexlinked_locus.py`: find one locus in chosen genomes and extract sex-linked hits.
- `add_genome_gametologs.py`: add U/V gametolog copies from other moss genomes to a locus
  alignment for a gene tree.

## Software

Run on the HiPerGator cluster (University of Florida) with SLURM. External programs were loaded as
environment modules; versions below are those named in the scripts or the cluster default.

| Program | Version |
|---|---|
| IQ-TREE | 3.1.2 |
| ASTER (wASTRAL) | 1.22 |
| MAFFT | 7.520 |
| trimAl | 1.4.1 |
| BLAST+ | 2.17.0 |
| samtools | 1.20 |
| PhyloNet | jar SHA-256 `a4f99544d47c71c5df2d9be1aab6277b89cdde234a9c2244be4d72866db279b8` |
| HyDe | 0.4.3 |
| Java | 17 |

Python and R packages: see `envs/`. Create an environment with
`conda env create -f envs/analysis.yml`.

## Running the code

The scripts were written for one project directory and contain **absolute paths**
(`/blue/mcdaniel/...`) and SLURM `#SBATCH` settings. To rerun them, change the path variables
at the top of each script (for example `W=`, `TS=`, `BASE=`) and the SLURM settings.
Input data are not included in this repository (see Data availability).

## Data availability

To be added: raw reads, locus alignments, gene trees and species trees (repository and accession
numbers).

## License

MIT (see `LICENSE`).
