# Indicator species analysis (Dufrene-Legendre IndVal) at ASV level, 13 sediments.
# Inputs : data/qiime2/feature-table_sediments.tsv, data/metadata/sample_metadata.tsv,
#          data/qiime2/taxonomy_GTDB.tsv
# Output : results/indicator_species_multipatt.csv  (all ASVs with p < 0.05)
# Cleaned from re-analysis/R-Analysis/indicator_species/indicator-species.R (analysis
# steps unchanged; plotting removed). Permutation p-values depend on the random seed;
# the published run used no fixed seed, so p-values may differ slightly on re-running.
# The table reported in the paper (results/indicator_species_ASV.tsv, Supplementary
# Table S2) adds mean relative abundances and flags the 32 ASVs with IndVal >= 0.981
# and p <= 0.007.
# Run:  Rscript scripts/05_indicator_species.R  (from any folder)
# Work from the repository root, wherever the script is started from
local({
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 1) setwd(normalizePath(file.path(dirname(f), "..")))
  else if (basename(getwd()) == "scripts") setwd("..")
})
suppressMessages({library(indicspecies); library(dplyr); library(readr); library(tibble)})
set.seed(42)
ft  <- read_tsv("data/qiime2/feature-table_sediments.tsv", show_col_types = FALSE)
md  <- read_tsv("data/metadata/sample_metadata.tsv", show_col_types = FALSE) %>%
  filter(Type == "Sediment")
tax <- read_tsv("data/qiime2/taxonomy_GTDB.tsv", show_col_types = FALSE)

m <- t(as.matrix(column_to_rownames(ft, "ASV_ID")[, md$SampleID]))
m <- m[, colSums(m) > 0, drop = FALSE]
grouping <- factor(md$Season, levels = c("Summer", "Winter"))
isa <- multipatt(m, grouping, control = how(nperm = 999))

res <- as.data.frame(isa$sign) %>% rownames_to_column("ASV_ID") %>%
  filter(!is.na(p.value) & p.value < 0.05) %>% arrange(desc(stat), p.value) %>%
  left_join(tax, by = "ASV_ID")
dir.create("results", showWarnings = FALSE)
write_csv(res, "results/indicator_species_multipatt.csv")
cat(nrow(res), "ASVs with p < 0.05;", sum(res$stat >= 0.981 & res$p.value <= 0.007),
    "with IndVal >= 0.981 and p <= 0.007\n")
