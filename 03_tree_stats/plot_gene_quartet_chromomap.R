#!/usr/bin/env Rscript
# GoFlag genes on the turgidum (S024) and androgynum (S022) chromosomes, coloured by the quartet
# topology each gene tree supports at the palustre | (turgidum + acuminatum) branch.
#   q1 = turgidum+acuminatum | palustre+others   (species tree)
#   q2 = turgidum+palustre   | acuminatum+others
#   q3 = acuminatum+palustre | turgidum+others
# Same gene = same colour in both genomes.
#
# Input : gene_genome_positions.tsv  (gene_genome_positions.py)
#         genome .fai files (chromosome lengths; Chr1-11 only)
# Output: <out>/gene_quartet_chromomap_{androgynum,turgidum}.html  (one self-contained file per
#         genome; SVG via the export button in each HTML)
#         <out>/chromomap_input/{S024,S022}_{chrom,annotation}.txt
#
# Usage (conda activate R_env):
#   Rscript plot_gene_quartet_chromomap.R [--min-width 60000]
# Genes are ~1-2 kb, invisible on 15-36 Mb chromosomes, so each segment is widened to at least
# --min-width bp around its centre FOR DISPLAY ONLY (true coordinates stay in the TSV).

suppressPackageStartupMessages({
  library(optparse)
  library(tidyverse)
  library(chromoMap)
  library(htmlwidgets)
})

option_list <- list(
  make_option("--positions", default = "../output/gene_quartet_map/gene_genome_positions.tsv"),
  make_option("--out", default = "../output/gene_quartet_map"),
  make_option("--min-width", type = "integer", default = 60000, dest = "min_width",
              help = "minimum displayed segment width in bp [default %default]"),
  make_option("--unresolved-color", default = "#cae884", dest = "unresolved_color",
              help = "colour of unresolved genes (tie between topologies) [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

# left to right in the figure
genomes <- tibble(
  sid   = c("S022", "S024"),
  label = c("androgynum", "turgidum"),
  fai   = c("/blue/mcdaniel/seyeonkim/synteny/aulacomnium/genome_input/auland/auland_renamed.fa.fai",
            "/blue/mcdaniel/seyeonkim/synteny/aulacomnium/genome_input/aultur/aultur_renamed.fa.fai")
)

# Category names sort alphabetically = colour order (chromoMap assigns colours in that order).
categories <- c(q1 = "1_q1", q2 = "2_q2", q3 = "3_q3", unresolved = "4_unresolved", missing = "5_missing")
cat_colors <- c("#4D94FF", "#FF4D4D", "#FFD700", opt$unresolved_color, "#D0D0D0")

pos <- read_tsv(opt$positions, show_col_types = FALSE)
in_dir <- file.path(opt$out, "chromomap_input")
dir.create(in_dir, showWarnings = FALSE, recursive = TRUE)

ch_files <- c(); data_files <- c()
for (i in seq_len(nrow(genomes))) {
  g <- genomes[i, ]
  fai <- read_tsv(g$fai, col_names = c("seq", "len", "o", "b", "w"), col_types = "cdddd") %>%
    filter(grepl("_Chr[0-9]+$", seq)) %>%
    mutate(n = as.integer(sub(".*_Chr", "", seq))) %>% arrange(n) %>%
    mutate(chrom = paste0(g$label, "_Chr", n))
  chrom_file <- file.path(in_dir, paste0(g$sid, "_chrom.txt"))
  fai %>% transmute(chrom, start = 1L, end = as.integer(len)) %>%
    write_tsv(chrom_file, col_names = FALSE)

  ann <- pos %>% filter(genome == g$sid) %>%
    inner_join(fai %>% select(seq, chrom, len), by = c("chrom" = "seq"), suffix = c("_raw", "")) %>%
    mutate(class = ifelse(class %in% names(categories), class, "missing"),
           mid = (start + end) / 2,
           w = pmax(end - start + 1, opt$min_width),
           s = pmax(1, round(mid - w / 2)), e = pmin(len, round(mid + w / 2))) %>%
    transmute(ElementName = paste0(gene, " (", class, ")"), ChromosomeName = chrom,
              Start = as.integer(s), End = as.integer(e), Category = unname(categories[class]))
  dropped <- setdiff(pos$gene[pos$genome == g$sid], sub(" .*", "", ann$ElementName))
  if (length(dropped)) message(g$sid, ": not on Chr1-11 (skipped): ", paste(dropped, collapse = ", "))

  # one 1-bp dummy element per category so every file has all categories -> fixed colours
  dummy <- tibble(ElementName = paste0("dummy_", categories), ChromosomeName = fai$chrom[1],
                  Start = 1L, End = 1L, Category = unname(categories))
  data_file <- file.path(in_dir, paste0(g$sid, "_annotation.txt"))
  bind_rows(dummy, ann) %>% write_tsv(data_file, col_names = FALSE)
  message(sprintf("%s %s: %d genes  (%s)", g$sid, g$label, nrow(ann),
                  paste(names(table(ann$Category)), table(ann$Category), sep = "=", collapse = ", ")))
  ch_files <- c(ch_files, chrom_file); data_files <- c(data_files, data_file)
}

# one self-contained HTML per genome (same settings as the first version, which rendered)
for (i in seq_len(nrow(genomes))) {
  w <- chromoMap(
    ch.files = ch_files[i],
    data.files = data_files[i],
    data_based_color_map = TRUE,
    data_type = "categorical",
    data_colors = list(cat_colors),
    segment_ann = TRUE,
    chr_color = "#f0f0f0",
    ploidy = 1,
    canvas_width = 1400,
    canvas_height = 800,
    title = paste0("A. ", genomes$label[i], " (", genomes$sid[i], "): GoFlag genes by quartet topology at palustre | (turgidum + acuminatum)"),
    export.options = TRUE
  )
  html_file <- normalizePath(file.path(opt$out, paste0("gene_quartet_chromomap_", genomes$label[i], ".html")),
                             mustWork = FALSE)
  saveWidget(w, file = html_file, selfcontained = TRUE)
  unlink(sub("\\.html$", "_files", html_file), recursive = TRUE)
  message("HTML saved: ", html_file)
}
message("Legend: ", paste(names(categories), cat_colors, sep = " = ", collapse = ", "))
