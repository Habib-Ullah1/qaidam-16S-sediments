# Figure 5: volcano plot of ANCOM-BC2 differential abundance, winter vs summer.
#
# Input : results/ancombc2_results_ASV.csv  (ANCOM-BC2 output at ASV level, Season
#         term, reference level = Summer; one row per ASV; lfc is NA for ASVs that
#         were filtered out before testing)
# Output: figures/main/Figure5.{pdf,png,tiff}  (180 mm wide, 300 dpi)
# Run:  Rscript scripts/06b_ancombc2_volcano_Figure5.R  (from any folder)
# Work from the repository root, wherever the script is started from
local({
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 1) setwd(normalizePath(file.path(dirname(f), "..")))
  else if (basename(getwd()) == "scripts") setwd("..")
})
suppressMessages({library(tidyverse)})
BASE <- 9; W <- 180 / 25.4; H <- 4.3

out <- read_csv("results/ancombc2_results_ASV.csv", show_col_types = FALSE) %>%
  filter(!is.na(lfc)) %>%
  mutate(Phylum = str_match(Taxon, "p__([^;]+)")[, 2] %>% replace_na("Unassigned"))
top <- out %>% count(Phylum, sort = TRUE) %>% filter(Phylum != "Unassigned") %>%
  slice(1:10) %>% pull(Phylum)
out <- out %>% mutate(Phylum = factor(if_else(Phylum %in% top, Phylum, "Other"),
                                      levels = c(top, "Other")))
cat("ASVs tested:", nrow(out), "| q < 0.05:", sum(out$q_val < 0.05), "| min q:",
    signif(min(out$q_val), 3), "\n")

pal <- c("#2E5E8E", "#C8761F", "#3E8E7E", "#A8324A", "#7B5AA6", "#8C6239",
         "#C2639A", "#4F8F3A", "#D9A441", "#2E8FA6", "#B8C0C6")
names(pal) <- levels(out$Phylum)
ymax <- max(1.5, -log10(min(out$q_val)) * 1.1, -log10(0.05) * 1.15)
xr <- max(abs(out$lfc)) * 1.05

p <- ggplot(out, aes(lfc, -log10(q_val))) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_point(aes(colour = Phylum), size = 1.3, alpha = 0.75, stroke = 0) +
  annotate("text", x = -xr, y = ymax, label = "Higher in summer", hjust = 0, vjust = 1,
           size = BASE / .pt, colour = "#C8761F", fontface = "bold") +
  annotate("text", x = xr, y = ymax, label = "Higher in winter", hjust = 1, vjust = 1,
           size = BASE / .pt, colour = "#1F5A80", fontface = "bold") +
  annotate("text", x = xr, y = -log10(0.05), label = "q = 0.05", hjust = 1, vjust = -0.5,
           size = BASE * 0.9 / .pt) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(limits = c(-xr, xr)) +
  scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "Log fold change, natural log (winter vs. summer)",
       y = expression(-log[10]~"(FDR-adjusted q)"), colour = "Phylum") +
  guides(colour = guide_legend(override.aes = list(size = 2.6, alpha = 1))) +
  theme_classic(base_size = BASE) +
  theme(axis.text = element_text(size = BASE * 0.95, colour = "black"),
        legend.text = element_text(size = BASE * 0.95),
        legend.title = element_text(size = BASE, face = "bold"),
        legend.key.height = unit(BASE * 1.25, "pt"),
        plot.margin = margin(4, 4, 4, 4))

dir.create("figures/main", showWarnings = FALSE, recursive = TRUE)
tryCatch(ggsave("figures/main/Figure5.pdf", p, width = W, height = H, device = cairo_pdf, bg = "white"),
         error = function(e) ggsave("figures/main/Figure5.pdf", p, width = W, height = H, device = "pdf", bg = "white"))
ggsave("figures/main/Figure5.png", p, width = W, height = H, dpi = 300, bg = "white")
ggsave("figures/main/Figure5.tiff", p, width = W, height = H, dpi = 300, compression = "lzw", bg = "white")
