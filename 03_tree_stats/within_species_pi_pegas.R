#!/usr/bin/env Rscript
# Cross-check of within_species_pi.py using an established package: pegas::nuc.div (Paradis 2010),
# which calls ape::dist.dna(model = "raw").
#  - pairwise deletion : same site rule as the Python script (sites dropped per pair)
#  - complete deletion : sites with any gap/N/ambiguity in that species are dropped; this version
#                        also gives Nei's (1987, eq. 10.7) analytic variance -> 95% CI = pi +/- 1.96 SE
# Usage: conda run -n R_env Rscript within_species_pi_pegas.R
suppressPackageStartupMessages(library(pegas))
D   <- "/blue/mcdaniel/seyeonkim/w.pablo/loci2genes/output/meso_aula_probe_flank/species_tree_concat"
OUT <- "/blue/mcdaniel/seyeonkim/w.pablo/tree_stats/output/within_species_pi"
aln  <- read.dna(file.path(D, "meso_aula_probe_flank_supermatrix.fasta"), format = "fasta", as.matrix = TRUE)
part <- readLines(file.path(D, "meso_aula_probe_flank_partition.txt"))
m    <- regmatches(part, regexec("\\S+,\\s*(\\S+)\\s*=\\s*(\\d+)-(\\d+)", part))
drop <- unlist(lapply(m, function(z) if (length(z) && z[2] == "L5892") as.integer(z[3]):as.integer(z[4])))
aln  <- aln[, -drop]
cat("columns after excluding L5892:", ncol(aln), "\n")

sp_of <- function(n) {
  if (grepl("P087_WF04|P088_WA03", n)) return("palustre")
  r <- regmatches(n, regexpr("(?<=Aulacomnium_)[a-z]+", n, perl = TRUE))
  if (length(r)) r else NA_character_
}
sp  <- vapply(rownames(aln), sp_of, "")
res <- list()
for (set in c("with_genome", "no_genome")) for (s in c("heterostichum","androgynum","palustre","turgidum","acuminatum")) {
  keep <- which(sp == s & (set == "with_genome" | !grepl("genome", rownames(aln))))
  x  <- aln[keep, ]
  pw <- nuc.div(x, pairwise.deletion = TRUE)
  cd <- del.colgapsonly(x, threshold = 1e-9)          # remove columns with any gap
  ok <- apply(as.character(cd), 2, function(col) all(col %in% c("a","c","g","t")))
  cd <- cd[, ok]                                      # also remove N / ambiguity codes
  v  <- nuc.div(cd, variance = TRUE)
  res[[length(res) + 1]] <- data.frame(species = s, sample_set = set, n = length(keep),
    pi_pairwise_del = pw, sites_complete_del = ncol(cd), pi_complete_del = v[1],
    nei_lo95 = max(0, v[1] - 1.96 * sqrt(v[2])), nei_hi95 = v[1] + 1.96 * sqrt(v[2]))
}
res <- do.call(rbind, res)
write.table(res, file.path(OUT, "pi_pegas.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res, digits = 4)
