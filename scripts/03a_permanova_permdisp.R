# PERMANOVA (adonis2) and PERMDISP for the 13 sediment samples, winter vs summer.
# Input : data/distance_matrices/dm_*.tsv  (QIIME2 core-metrics distances, rarefied to
#         63,236 reads, subset to the 13 sediment samples)
# Output: results/permanova_results.tsv
# Run:  Rscript scripts/03a_permanova_permdisp.R  (from any folder)
# Work from the repository root, wherever the script is started from
local({
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 1) setwd(normalizePath(file.path(dirname(f), "..")))
  else if (basename(getwd()) == "scripts") setwd("..")
})
suppressMessages(library(vegan)); set.seed(42)
sed <- c("C2","C3","C5","C6","C7","C9","C10", paste0("H", 1:6))
season <- factor(ifelse(grepl("^C", sed), "Summer", "Winter"))
L <- c(`Bray-Curtis` = "dm_Bray-Curtis.tsv", `Weighted UniFrac` = "dm_Weighted_UniFrac.tsv",
       Jaccard = "dm_Jaccard.tsv")
res <- do.call(rbind, lapply(names(L), function(n) {
  D <- as.matrix(read.delim(file.path("data/distance_matrices", L[[n]]), row.names = 1,
                            check.names = FALSE))[sed, sed]
  a <- adonis2(as.dist(D) ~ season, permutations = 9999)
  b <- permutest(betadisper(as.dist(D), season), permutations = 9999)
  data.frame(Metric = n, n = 13, R2 = round(a$R2[1], 4), F = round(a$F[1], 4), p = a$`Pr(>F)`[1],
             PERMDISP_F = round(b$tab$F[1], 4), PERMDISP_p = b$tab$`Pr(>F)`[1],
             basis = "QIIME2 distance matrix, 13 sediments", permutations = 9999)
}))
dir.create("results", showWarnings = FALSE)
print(res); write.table(res, "results/permanova_results.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
