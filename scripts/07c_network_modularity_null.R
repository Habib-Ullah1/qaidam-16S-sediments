# Network modularity versus degree-preserving null models (main text, Results).
# Louvain modularity over 100 seeds for each observed network, and over 200
# degree-preserving randomisations (igraph rewire, keeping_degseq, 10 x edges swaps).
# Inputs : data/derived/network/{summer,winter}/{edges,nodes}.tsv
# Output : results/network_modularity.tsv
# Published values: summer 0.558 +/- 0.005, null 0.287; winter 0.601 +/- 0.004, null 0.324.
# This script was written to reproduce them because the original was not found; it gives
# summer 0.558 +/- 0.004 (null 0.288) and winter 0.601 +/- 0.005 (null 0.324).
# Run:  Rscript scripts/07c_network_modularity_null.R  (from any folder)
# Work from the repository root, wherever the script is started from
local({
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 1) setwd(normalizePath(file.path(dirname(f), "..")))
  else if (basename(getwd()) == "scripts") setwd("..")
})
suppressMessages(library(igraph))
out <- do.call(rbind, lapply(c("summer", "winter"), function(s) {
  e <- read.delim(file.path("data/derived/network", s, "edges.tsv"))
  n <- read.delim(file.path("data/derived/network", s, "nodes.tsv"))
  g <- simplify(graph_from_data_frame(e[, 1:2], directed = FALSE, vertices = n[, 1]))
  q <- sapply(1:100, function(k) { set.seed(k); modularity(cluster_louvain(g)) })
  set.seed(1)
  qn <- sapply(1:200, function(k) {
    r <- rewire(g, keeping_degseq(niter = ecount(g) * 10)); set.seed(k)
    modularity(cluster_louvain(r)) })
  data.frame(Campaign = s, Nodes = vcount(g), Edges = ecount(g),
             Density = round(edge_density(g), 4), Modularity_mean = round(mean(q), 3),
             Modularity_sd = round(sd(q), 3), Null_mean = round(mean(qn), 3),
             Null_sd = round(sd(qn), 3), Excess = round(mean(q) - mean(qn), 3))
}))
dir.create("results", showWarnings = FALSE)
print(out); write.table(out, "results/network_modularity.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
