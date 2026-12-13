# Recent speciation from large ancestral populations in an ancient, species-poor moss lineage

## Introduction
Species richness is distributed unevenly across the tree of life, and even sister lineages, which have had the same time to diversify, can differ by orders of magnitude. Most studies explain such contrasts from the species-rich side, by asking what accelerated diversification (Rabosky, 2009; Donoghue & Sanderson, 2015). Species-poor lineages receive less attention, partly because diversification rates estimated from few tips are imprecise (Davis et al., 2013). Their history can still be read in two ways. Divergence times show whether the surviving lineages persisted separately for a long time or arose recently (Near et al., 2014). For recent divergences, conflict among gene trees can show how species formed, through incomplete lineage sorting, gene flow or, where sex is genetically determined, sex-linked genes.
 
The moss order Aulacomniales shows this contrast. It split from Hypnanae, the largest radiation of mosses (~6,000 species; Johnson et al., 2016; Liu et al., 2019), in the Jurassic (Sánchez-Ganfornina & Bell, 2024), yet contains only 12 species (Bell et al., 2007). It may also hold both kinds of history. *Hymenodontopsis* and *Mesochaete* have narrow Southern Hemisphere ranges, including an Australasia–South America disjunction, whereas several *Aulacomnium* species are widespread and overlap across the boreal zone, and most species are dioicous. Using target enrichment with the GoFlag 451 probe set (Breinholt et al., 2021), we date these divergences and separate the sources of gene tree conflict to ask how this ancient, species-poor lineage assembled its diversity.

---

## Results & Discussion
Aulacomniales and Hypnanae have had the same time to diversify since the Jurassic, yet differ in richness by more than two orders of magnitude. The order combines lineages that have persisted separately since the Jurassic and Cretaceous with three *Aulacomnium* species that diverged in the Miocene. Only these young divergences retain a genomic record of speciation, and that record points to incomplete lineage sorting in large ancestral populations rather than to gene flow.


### Old divergences record persistence but not process
The three genera split in the mid-Jurassic, and within *Aulacomnium*, *A. heterostichum* and *A. androgynum* separated from the remaining species about 102 and 65 Ma, long before the PAT clade (*A.palustre*, *A.acuminatum*, and *A.turgidum*) diverged. The deepest split within *H. mnioides* (~70 Ma) predates the final separation of South America, Antarctica and Australia (van den Ende et al., 2017), so Gondwanan vicariance remains plausible (McDaniel & Shaw, 2003). However, many bryophyte disjunctions once attributed to vicariance are now explained by long-distance dispersal (Patiño & Vanderpoorten, 2018), and present ranges cannot show where old lineages arose (Losos & Glor, 2003). Because lineage sorting at these nodes is nearly complete, the genome cannot fill this gap.


![Phylogenetic relationships and divergence-time estimates of Aulacomniales.](figures/figure1.jpg)
**Figure 1. Phylogenetic relationships and divergence-time estimates of Aulacomniales.** The left panel shows the time-calibrated phylogeny inferred using RelTime, with node ages expressed in millions of years (Ma). Horizontal bars indicate uncertainty in divergence-time estimates, while black and white circles represent secondary and fossil calibration points, respectively. The right panel shows the ML phylogeny inferred from 420 loci representing 230 nuclear genes. Pie charts at internal nodes represent quartet frequencies from wASTRAL. Node support values are reported as UFBoot, SH-aLRT, and local posterior probability (LPP), respectively. Support values are shown only when at least one metric is below its maximum (100/100/1), except within the Aulacomnium, where intraspecific relationships generally received lower support.


### Young divergences retain a genomic record
The PAT clade diverged in the Miocene (16.4 and 12.6 Ma), long before the Pleistocene glaciations, which have since repeatedly reshaped boreal ranges (Hewitt, 2000). The present overlap of the three species therefore says little about how they diverged. Their genomes, however, are still unsorted. Within the clade, only 43–57% of quartets supported the species tree and internal branches were short (0.16–0.43 CU), whereas deeper nodes were supported by nearly all quartets. Much of this conflict remained after poorly supported branches were collapsed.


![ASTRAL species tree with quartet support](figures/figure2.png)
**Figure 2. ASTRAL species tree with quartet support(left) and cloudogram(right).** Pie charts at internal nodes represent quartet frequencies from ASTRAL. Node support values are reported as gCF and sCF (%) (top of the branch) and coalescent unit (bottom of the branch). The cloudogram shows all the gene tress in grey line, species tree in black, and one sex-linked gene tree in red line.


Gene flow did not explain the remaining conflict. HyDe detected no hybridization in any of 30 triplets, the single reticulation inferred by PhyloNet had a negligible inheritance probability (γ ≈ 0.01–0.02), the two alternative topologies occurred at similar frequencies(Figure 2), and discordant loci did not cluster along the genome (Figure S1; Hibbins & Hahn, 2022). Early gene flow between sister lineages cannot be excluded, but ILS is the simpler explanation. The two divergences followed a ~49 Myr stem in close succession, and each species was monophyletic in only 8–25% of gene trees. Such persistent ancestral polymorphism implies large ancestral populations. High nucleotide diversity in all three species today (0.74–1.06%), about twice their net divergence, is consistent with this (Figure 3). Sex linkage added little: only one locus was sex-linked, and excluding it did not change the species tree.


![Nucleotide diversity and divergence among Aulacomnium species](figures/figure3.png)

**Figure 3. Nucleotide diversity and divergence in *Aulacomnium*.** Top: species tree of the five *Aulacomnium* species with nodes numbered 1–4 (left), and within-species nucleotide diversity (π) with 95% confidence intervals from bootstrapping genes (right). Species of the PAT clade are shown in pink; n is the number of samples, including genome assemblies. Bottom: absolute divergence (Dxy) between the two groups split at each node, divided into the mean π within the two groups (yellow) and net divergence (Da, blue). Black lines show the 95% confidence interval of Dxy. The right panel shows the same values as shares of Dxy; the Da share equals Fst. At the young nodes 3 and 4, Da is smaller than the diversity within species, whereas at the old nodes 1 and 2 nearly all divergence accumulated after the split. The sex-linked gene L5892 was excluded.


### Taxonomic implications
*Aulacomnium heterostichum* diverged from its congeners about 102 Ma and is distinct in leaf form, sexual condition and propagules, supporting its recognition as *Arrhenopterum* (Miller, 1976). Divergences within *H. mnioides* are older than most interspecific divergences in the order, reinforcing the possibility of cryptic species (McDaniel & Shaw, 2003).

The few species of Aulacomniales thus reflect long persistence punctuated by occasional speciation: dates show how long lineages have persisted, whereas gene tree conflict shows how species formed.


---

## Methods
### i. Phylogenetic inference
Phylogenetic relationships were inferred using two complementary approaches: (i) concatenation-based Maximum Likelihood (ML) and (ii) a Multispecies Coalescent (MSC). For ML inference, gene alignments were concatenated into a supermatrix and analyzed in IQ-TREE v3.0.1 (Wong et al., 2026). Substitution models and partitioning schemes were selected using ModelFinder (Kalyaanamoorthy et al., 2017) under a partition model. Branch support was assessed using 1,000 ultrafast bootstrap (UFBoot; Hoang et al., 2018) and 1,000 SH-aLRT replicates (Guindon et al., 2010), with further optimization using nearest-neighbor interchange. For the MSC, individual gene trees were independently inferred using IQ-TREE v3.0.1 with 1,000 UFBoot replicates. The resulting gene trees were combined and analyzed using weighted ASTRAL v1.25 (Zhang and Mirarab, 2022) with the default hybrid weighting scheme and expanded heuristic search, and scoring the ASTRAL topology.

### ii. Molecular dating
Divergence times were estimated using the RelTime method (Tamura et al., 2012; Tamura et al., 2018), implemented in MEGA12 (Kumar et al., 2024). We applied seven temporal calibrations, comprising four secondary calibrations derived from Bechteler et al. (2023) and three fossil-based minimum-age constraints. Secondary calibrations were assigned to four deep nodes: (i) the divergence of Orthodontiales from the remaining lineages (180 Ma; 135–220 Ma), (ii) the crown node of Orthodontiales (154 Ma; 109–195 Ma), (iii) the divergence between Aulacomniales and pleurocarpous mosses (178 Ma; 133–219 Ma), and (iv) the crown node of Aulacomniales (169 Ma; 124–210 Ma). The age ranges were used as minimum and maximum calibration bounds with uniform distribution. Additionally, three fossil taxa were used to establish minimum-age constraints: *Aulacomnium heterostichoides* (≥47.8 Ma; Janssens et al., 1979) for the crown node of *Aulacomnium*, *Vetiplanaxis pyrrhobryoides* N.E. Bell (≥99 Ma; Bell and York, 2007) for the crown node of Hypnodendrales, and *Tricosta plicata* G.W.K. Shelton, Stockey, Rothwell & Tomescu (≥136 Ma; Shelton et al., 2015) for the crown node of Hypnanae. We implemented a GTR (+G+I) model of nucleotide substitutions and evolutionary rate differences among sites.

### iii. Gene tree discordance analyses
#### Concordance factors 
We calculated gene concordance factors (gCF) and site concordance factors (sCF) with IQ-TREE v.3.1.2 (Minh et al., 2020; Mo et al., 2023; Lanfear and Hahn, 2024). We used the likelihood-based sCF (100 quartets per branch). For this analysis, the ASTRAL topology was fixed, branch length was reestimated, and the merged partition models selected for the concatenated analysis were applied. 

#### Phylogenetic network analyses
To test whether hybridization contributed to gene tree discordance, we inferred phylogenetic networks with PhyloNet v3.8.5 (Wen et al., 2018). Samples were assigned to six species units: the five *Aulacomnium* species and *Mesochaete*, with both *Mesochaete* species combined into a single outgroup unit. Gene trees were prepared as follows. To assess the effect of gene tree estimation error, internal branches with UFBoot support below a given threshold were collapsed into polytomies, using three thresholds (0, 50 and 95). Gene trees were then rooted on the branch separating *Aulacomnium* from *Mesochaete*. Trees lacking *Mesochaete* (18 trees), trees with supported non-monophyly of *Aulacomnium* (1) and trees containing fewer than three species units (1) were excluded. This left 208 of the 228 gene trees at each threshold, and only their topologies were used in subsequent analyses. Networks with zero to three reticulations were inferred with maximum pseudo-likelihood (InferNetwork_MPL; Yu and Nakhleh, 2015), with 50 independent searches per run. For each threshold and number of reticulations, the analysis was repeated three times with different random seeds, resulting in 36 runs. Pseudo-likelihood scores of the same topology differed among replicate runs, indicating that branch-length optimization converged to different local optima. Pseudo-likelihood scores were therefore not used to compare networks. Instead, all topologies recovered as the best network in at least one run (n = 12, including the species tree) were collected as candidates. Each candidate was re-scored under the full likelihood of rooted gene tree topologies, with branch lengths and inheritance probabilities (γ) optimized (CalGTProb-o; Yu et al., 2012). We created subsamples by randomly selecting one sample per species from each gene tree, since full likelihood for all samples was computationally infeasible. For each subsample, Akaike Information Criterion (AIC) and Bayesian Information Criterion (BIC) were calculated. A network was considered to fit better than the species tree when ΔAIC or ΔBIC relative to the tree was < −2. A reticulation was considered supported only if it fit better than the tree in most subsamples and under more than one support threshold.
We additionally tested for hybridization using HyDe v0.4.3 (Blischak et al., 2018), which detects hybridization from site-pattern frequencies in the alignment (24 samples, 446,705 sites). Sites with missing or ambiguous data were excluded. All possible triplets of *Aulacomnium* species were tested.

#### Identification and phylogenetic analysis of a sex-linked gene
We identified sex-linked genes using the UVfinder pipeline (Kim et al., 2026) in the two chromosome-level genome assemblies available for *Aulacomnium*: *A. turgidum* and *A. androgynum*. A maximum likelihood gene tree was inferred with IQ-TREE v3.1.2 under the best-fit model selected by ModelFinder according to BIC (TPM3u+F+G4), with 1,000 ultrafast bootstrap replicates.

### iv. Genetic diversity, divergence and genealogical sorting
Nucleotide diversity and divergence were calculated from the concatenated alignment of the *Mesochaete*–*Aulacomnium* dataset, with each gene treated as a separate partition. Two samples were compared only at sites where both had an unambiguous base (pairwise deletion). The sex-linked gene L5892 was excluded. Within-species nucleotide diversity (π) was the mean p-distance between samples of the same species. Absolute divergence (Dxy) was the mean p-distance between samples of two species or of the two groups split at each node of the species tree. Net divergence (Da) was calculated as Dxy minus the mean π of the two groups, and Hudson's Fst as Da/Dxy (Hudson et al., 1992; Bhatia et al., 2013). All values were pooled over genes as the sum of differences divided by the sum of compared sites, and 95% confidence intervals were obtained by bootstrapping genes (1,000 replicates). To compare the time since each split with the size of the populations, Da was divided by the mean π of the two groups (Da/π); values well below one indicate that too little time has passed for gene lineages to sort.

To identify genes with unusually low divergence between species of the PAT clade, which is expected after gene flow, we calculated the relative node depth (RND; Feder et al., 2005) for each gene and species pair as Dxy between the two species divided by their mean Dxy to an outgroup species (*A. androgynum*, or *A. heterostichum* as a check). Genes with fewer than 300 compared sites were excluded. Low outliers were identified with a robust z-score of log(RND) and a Benjamini–Hochberg false discovery rate below 0.05. We then tested whether low-RND genes were clustered along the *A. turgidum* chromosomes, as expected for recently introgressed regions, by shuffling RND values among gene positions (10,000 permutations).

To measure how completely each species was sorted in the gene trees, we calculated the genealogical sorting index (gsi; Cummings et al., 2008) for each *Aulacomnium* species in each *Mesochaete*-rooted gene tree. The gsi ranges from 0 (samples maximally mixed with other species) to 1 (monophyly). Gene-level values were averaged into an ensemble gsi, and its significance was tested by shuffling species labels among the *Aulacomnium* samples of each tree (1,000 permutations). The analysis was repeated after collapsing branches with UFBoot below 50 to assess the effect of gene tree estimation error.


>The code for all analyses, with the order in which the scripts were run, is described in the [README](README.md#workflow).

## Reference

Bechteler, J., Peñaloza-Bojacá, G., Bell, D., et al. (2023). Comprehensive phylogenomic time tree of bryophytes reveals deep relationships and uncovers gene incongruences in the last 500 million years of diversification. *American Journal of Botany*, 110, e16249.

Bell, N. E., Quandt, D., O'Brien, T. J., & Newton, A. E. (2007). Taxonomy and phylogeny in the earliest diverging pleurocarps: square holes and bifurcating pegs. *The Bryologist*, 110, 533–560.

Bell, N. E., & York, P. V. (2007). *Vetiplanaxis pyrrhobryoides*, a new fossil moss genus and species from Middle Cretaceous Burmese amber. *The Bryologist*, 110, 514–520.

Bhatia, G., Patterson, N., Sankararaman, S., & Price, A. L. (2013). Estimating and interpreting F<sub>ST</sub>: the impact of rare variants. *Genome Research*, 23, 1514–1521.

Blischak, P. D., Chifman, J., Wolfe, A. D., & Kubatko, L. S. (2018). HyDe: a Python package for genome-scale hybridization detection. *Systematic Biology*, 67, 821–829.

Breinholt, J. W., Carey, S. B., Tiley, G. P., Davis, E. C., Endara, L., McDaniel, S. F., et al. (2021). A target enrichment probe set for resolving the flagellate land plant tree of life. *Applications in Plant Sciences*, 9, e11406.

Cummings, M. P., Neel, M. C., & Shaw, K. L. (2008). A genealogical approach to quantifying lineage divergence. *Evolution*, 62, 2411–2422.

Davis, M. P., Midford, P. E., & Maddison, W. (2013). Exploring power and parameter estimation of the BiSSE method for analyzing species diversification. *BMC Evolutionary Biology*, 13, 38.

Donoghue, M. J., & Sanderson, M. J. (2015). Confluence, synnovation, and depauperons in plant diversification. *New Phytologist*, 207, 260–274.

Feder, J. L., Xie, X., Rull, J., Velez, S., Forbes, A., Leung, B., Dambroski, H., Filchak, K. E., & Aluja, M. (2005). Mayr, Dobzhansky, and Bush and the complexities of sympatric speciation in *Rhagoletis*. *Proceedings of the National Academy of Sciences USA*, 102, 6573–6580.

Guindon, S., Dufayard, J.-F., Lefort, V., Anisimova, M., Hordijk, W., & Gascuel, O. (2010). New algorithms and methods to estimate maximum-likelihood phylogenies: assessing the performance of PhyML 3.0. *Systematic Biology*, 59, 307–321.

Hewitt, G. (2000). The genetic legacy of the Quaternary ice ages. *Nature*, 405, 907–913.

Hibbins, M. S., & Hahn, M. W. (2022). Phylogenomic approaches to detecting and characterizing introgression. *Genetics*, 220, iyab173.

Hoang, D. T., Chernomor, O., von Haeseler, A., Minh, B. Q., & Vinh, L. S. (2018). UFBoot2: improving the ultrafast bootstrap approximation. *Molecular Biology and Evolution*, 35, 518–522.

Hudson, R. R., Slatkin, M., & Maddison, W. P. (1992). Estimation of levels of gene flow from DNA sequence data. *Genetics*, 132, 583–589.

Janssens, J. A., Horton, D. G., & Basinger, J. F. (1979). *Aulacomnium heterostichoides* sp. nov., an Eocene moss from south central British Columbia. *Canadian Journal of Botany*, 57, 2150–2161.

Johnson, M. G., Malley, C., Goffinet, B., Shaw, A. J., & Wickett, N. J. (2016). A phylotranscriptomic analysis of gene family expansion and evolution in the largest order of pleurocarpous mosses (Hypnales, Bryophyta). *Molecular Phylogenetics and Evolution*, 98, 29–40.

Kalyaanamoorthy, S., Minh, B. Q., Wong, T. K. F., von Haeseler, A., & Jermiin, L. S. (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nature Methods*, 14, 587–589.

Kim, S., et al. (2026). UVfinder. bioRxiv 2026.07.01.735932; doi: https://doi.org/10.64898/2026.07.01.735932

Kumar, S., Stecher, G., Suleski, M., Sanderford, M., Sharma, S., & Tamura, K. (2024). MEGA12: Molecular Evolutionary Genetic Analysis version 12 for adaptive and green computing. *Molecular Biology and Evolution*, 41, msae263.

Lanfear, R., & Hahn, M. W. (2024). The meaning and measure of concordance factors in phylogenomics. *Molecular Biology and Evolution*, 41, msae214.

Liu, Y., Johnson, M. G., Cox, C. J., Medina, R., Devos, N., Vanderpoorten, A., et al. (2019). Resolution of the ordinal phylogeny of mosses using targeted exons from organellar and nuclear genomes. *Nature Communications*, 10, 1485.

Losos, J. B., & Glor, R. E. (2003). Phylogenetic comparative methods and the geography of speciation. *Trends in Ecology & Evolution*, 18, 220–227.

McDaniel, S. F., & Shaw, A. J. (2003). Phylogeographic structure and cryptic speciation in the trans-Antarctic moss *Pyrrhobryum mnioides*. *Evolution*, 57, 205–215.

Miller. (2014).Quaternary Fossill Bryophytes In North America: A Synopsis of the Record and Some Phytogeographic Implications. *The Journal of the Hattori Botanical Laboratory*, 41, 73–85.

Minh, B. Q., Hahn, M. W., & Lanfear, R. (2020). New methods to calculate concordance factors for phylogenomic datasets. *Molecular Biology and Evolution*, 37, 2727–2733.

Mo, Y. K., Lanfear, R., Hahn, M. W., & Minh, B. Q. (2023). Updated site concordance factors minimize effects of homoplasy and taxon sampling. *Bioinformatics*, 39, btac741.

Near, T. J., Dornburg, A., Tokita, M., Suzuki, D., Brandley, M. C., & Friedman, M. (2014). Boom and bust: ancient and recent diversification in bichirs (Polypteridae: Actinopterygii), a relictual lineage of ray-finned fishes. *Evolution*, 68, 1014–1026.

Patiño, J., & Vanderpoorten, A. (2018). Bryophyte biogeography. *Critical Reviews in Plant Sciences*, 37, 175–209.

Rabosky, D. L. (2009). Ecological limits and diversification rate: alternative paradigms to explain the variation in species richness among clades and regions. *Ecology Letters*, 12, 735–743.

Sánchez-Ganfornina, D., & Bell, N. E. (2024). Phylogeny, chronology, and phylogeography in Australasian Hypnodendraceae. *Botanical Journal of the Linnean Society*, 206, 214–230. https://doi.org/10.1093/botlinnean/boae020

Shelton, G. W. K., Stockey, R. A., Rothwell, G. W., & Tomescu, A. M. F. (2015). Exploring the fossil history of pleurocarpous mosses: Tricostaceae fam. nov. from the Cretaceous of Vancouver Island, Canada. *American Journal of Botany*, 102, 1883–1900.

Tamura, K., Battistuzzi, F. U., Billing-Ross, P., Murillo, O., Filipski, A., & Kumar, S. (2012). Estimating divergence times in large molecular phylogenies. *Proceedings of the National Academy of Sciences USA*, 109, 19333–19338.

Tamura, K., Tao, Q., & Kumar, S. (2018). Theoretical foundation of the RelTime method for estimating divergence times from variable evolutionary rates. *Molecular Biology and Evolution*, 35, 1770–1782.

van den Ende, C., White, L. T., & van Welzen, P. C. (2017). The existence and break-up of the Antarctic land bridge as indicated by both amphi-Pacific distributions and tectonics. *Gondwana Research*, 44, 219–227.

Wen, D., Yu, Y., Zhu, J., & Nakhleh, L. (2018). Inferring phylogenetic networks using PhyloNet. *Systematic Biology*, 67, 735–740.

Wong, T. K. F., Ly-Trong, N., Ren, H., et al. (2026). IQ-TREE 3: phylogenomic inference software using complex evolutionary models. *Molecular Biology and Evolution*, msag117. https://doi.org/10.1093/molbev/msag117

Yu, Y., Degnan, J. H., & Nakhleh, L. (2012). The probability of a gene tree topology within a phylogenetic network with applications to hybridization detection. *PLoS Genetics*, 8, e1002660.

Yu, Y., & Nakhleh, L. (2015). A maximum pseudo-likelihood approach for phylogenetic networks. *BMC Genomics*, 16(Suppl 10), S10.

Zhang, C., & Mirarab, S. (2022). Weighting by gene tree uncertainty improves accuracy of quartet-based species trees. *Molecular Biology and Evolution*, 39, msac215.
