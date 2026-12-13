# ==========================================================================
# Figure 6: Neutral community model (Sloan et al. 2006), summer (A) and winter (B)
#
# Inputs : data/qiime2/feature-table_sediments.tsv (ASV counts, 13 sediments)
#          data/metadata/sample_metadata.tsv (SampleID, Season, Type)
# Outputs: figures/main/Figure6.{pdf,png,tiff}  (180 mm wide, 300 dpi)
#          results/NCM_Summer_results.csv, results/NCM_Winter_results.csv,
#          results/NCM_fit_statistics.csv
# Expected: Summer m = 0.00829, R2 = 0.173; Winter m = 0.0100, R2 = 0.148
# Run:  Rscript scripts/08_neutral_model_Figure6.R  (from any folder)
# ==========================================================================
# Work from the repository root, wherever the script is started from
local({
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 1) setwd(normalizePath(file.path(dirname(f), "..")))
  else if (basename(getwd()) == "scripts") setwd("..")
})
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(minpack.lm))
suppressPackageStartupMessages(library(Hmisc))
suppressPackageStartupMessages(library(stats4))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(scales))

# ==========================================================================
# 0. Page geometry and type
# ==========================================================================
PAGE_W <- 180 / 25.4   # Frontiers double-column width (180 mm), inches
PAGE_H <- 9.2      # printable height (used only for the fit check)
BASE   <- 9        # pt, the TRUE printed size of the axis text
FONT   <- "Arial"   # Helvetica-like; falls back to the default sans font if absent
INK    <- "black"

PANEL_ASPECT   <- 0.92   # panel height / panel width
POINT_DIAM_MM  <- 1.15   # drawn point diameter
POINT_ALPHA    <- 0.75
SHOW_PERCENT   <- TRUE   # add the % of ASVs per category under m and R^2

# ---- Paths -------------------------------------------------------------
output_dir <- "figures/main"
results_dir <- "results"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

feature_table_file <- "data/qiime2/feature-table_sediments.tsv"
metadata_file      <- "data/metadata/sample_metadata.tsv"

for (f in c(feature_table_file, metadata_file)) {
  if (!file.exists(f)) stop("Input not found: ", f,
                            "\nThe metadata needs SampleID, Season and Type columns.")
}

# ==========================================================================
# 1. Read and align
# ==========================================================================
otu <- read_tsv(feature_table_file, show_col_types = FALSE)
colnames(otu)[1] <- "ASV_ID"
metadata <- read_tsv(metadata_file, show_col_types = FALSE)
if ("Type" %in% colnames(metadata)) metadata <- metadata %>% filter(Type == "Sediment")

missing <- setdiff(metadata$SampleID, colnames(otu))
if (length(missing) > 0)
  stop("These metadata samples are not columns of the feature table: ",
       paste(missing, collapse = ", "))

otu     <- otu %>% select(ASV_ID, all_of(metadata$SampleID))
otu_mat <- as.data.frame(t(otu %>% column_to_rownames("ASV_ID")))

cat("\n================ DIAGNOSTICS ================\n")
cat("Sediment samples:", nrow(otu_mat), "| ASVs:", ncol(otu_mat), "\n")
print(table(metadata$Season))

# ==========================================================================
# 2. Sloan NCM fit
# ==========================================================================
sncm.fit <- function(spp, stats = TRUE) {
  options(warn = -1)
  N   <- mean(apply(spp, 1, sum))
  p.m <- apply(spp, 2, mean); p.m <- p.m[p.m != 0]; p <- p.m / N
  spp.bi <- 1 * (spp > 0)
  freq <- apply(spp.bi, 2, mean); freq <- freq[freq != 0]
  C <- merge(p, freq, by = 0)
  C <- as.data.frame(C[!(apply(C, 1, function(y) any(y == 0))), ])
  p <- C[, 2]; freq <- C[, 3]; names(p) <- C[, 1]; names(freq) <- C[, 1]
  d <- 1 / N
  m.fit <- nlsLM(freq ~ pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE),
                 start = list(m = 0.1))
  m.ci <- confint(m.fit, 'm', level = 0.95)
  freq.pred <- pbeta(d, N * coef(m.fit) * p, N * coef(m.fit) * (1 - p), lower.tail = FALSE)
  Rsqr <- 1 - (sum((freq - freq.pred)^2)) / (sum((freq - mean(freq))^2))
  pred.ci <- binconf(freq.pred * nrow(spp), nrow(spp), alpha = 0.05,
                     method = "wilson", return.df = TRUE)
  if (stats) {
    data.frame(m = coef(m.fit), m_lower = m.ci[1], m_upper = m.ci[2],
               Rsqr = Rsqr, N = N, Samples = nrow(spp), Richness = length(p))
  } else {
    A <- as.data.frame(cbind(p, freq, freq.pred, pred.ci[, 2:3]))
    colnames(A) <- c('p', 'freq', 'freq.pred', 'pred.lwr', 'pred.upr')
    A$ASV_ID <- rownames(A)
    A
  }
}

CAT_LEVELS <- c("Above Prediction (Selection)",
                "Below Prediction (Exclusion)",
                "Neutral (Stochastic)")
CAT_COLS <- c("Above Prediction (Selection)" = "#E41A1C",
              "Below Prediction (Exclusion)" = "#377EB8",
              "Neutral (Stochastic)"         = "grey62")

PT_CONST   <- tryCatch(ggplot2::.pt, error = function(e) 72.27 / 25.4)
point_size <- function(mm) mm / 25.4 * (72 / (0.75 * PT_CONST))
text_size  <- function(pt) pt / PT_CONST

# ==========================================================================
# 3. One panel
# ==========================================================================
run_ncm_for_group <- function(group_name, show_y) {
  ids  <- metadata$SampleID[metadata$Season == group_name]
  spp  <- otu_mat[rownames(otu_mat) %in% ids, ]
  st   <- sncm.fit(spp, stats = TRUE)
  pred <- sncm.fit(spp, stats = FALSE)
  
  pred <- pred %>%
    mutate(Category = case_when(
      # 1e-9 tolerance: ASVs present in every sample have freq = 1 and an upper
      # bound of 1 that can differ from 1 only by floating-point rounding
      freq > pred.upr + 1e-9 ~ "Above Prediction (Selection)",
      freq < pred.lwr - 1e-9 ~ "Below Prediction (Exclusion)",
      TRUE            ~ "Neutral (Stochastic)")) %>%
    arrange(p)                      # lines must follow p, not ASV_ID
  
  pct <- pred %>% count(Category) %>% mutate(pct = 100 * n / sum(n))
  getp <- function(k) { v <- pct$pct[pct$Category == k]; if (length(v)) v else 0 }
  
  # neutral first so the coloured points are not buried under grey
  pts <- pred %>%
    mutate(Category = factor(Category, levels = CAT_LEVELS)) %>%
    arrange(factor(Category, levels = rev(CAT_LEVELS)))
  
  lab <- paste0("italic(m) == ", signif(st$m, 3),
                " ~ ' | ' ~ italic(R)^2 == ", signif(st$Rsqr, 3))
  
  p <- ggplot(pred, aes(x = p, y = freq)) +
    geom_point(data = pts, aes(colour = Category),
               size = point_size(POINT_DIAM_MM), alpha = POINT_ALPHA, stroke = 0) +
    geom_line(aes(y = pred.lwr), linetype = "dashed", colour = "grey35", linewidth = 0.35) +
    geom_line(aes(y = pred.upr), linetype = "dashed", colour = "grey35", linewidth = 0.35) +
    geom_line(aes(y = freq.pred), colour = "black", linewidth = 0.6) +
    scale_colour_manual(values = CAT_COLS, breaks = CAT_LEVELS, limits = CAT_LEVELS) +
    scale_x_log10(labels = trans_format("log10", math_format(10^.x))) +
    scale_y_continuous(limits = c(0, 1.20), breaks = seq(0, 1, 0.25),
                       expand = expansion(mult = c(0.01, 0))) +
    annotate("text", x = min(pred$p) * 1.3, y = 1.19, hjust = 0, vjust = 1,
             label = lab, parse = TRUE, size = text_size(BASE),
             family = FONT, colour = INK) +
    labs(x = "Mean relative abundance", y = if (show_y) "Occurrence frequency" else NULL,
         tag = if (show_y) "A" else "B") +
    theme_bw(base_size = BASE, base_family = FONT) +
    theme(
      legend.position  = "none",
      panel.grid       = element_blank(),
      panel.border     = element_rect(colour = INK, linewidth = 0.4, fill = NA),
      axis.text        = element_text(colour = INK, size = BASE * 0.95),
      axis.title       = element_text(colour = INK, size = BASE),
      axis.ticks       = element_line(colour = INK, linewidth = 0.3),
      aspect.ratio     = PANEL_ASPECT,
      plot.tag         = element_text(size = BASE * 1.5, face = "bold",
                                      family = FONT, colour = INK),
      plot.tag.position = c(0, 1),
      plot.margin      = margin(2, 3, 2, 2)
    )
  
  if (SHOW_PERCENT) {
    sub <- sprintf("selection %.1f%%  |  exclusion %.1f%%  |  neutral %.1f%%",
                   getp(CAT_LEVELS[1]), getp(CAT_LEVELS[2]), getp(CAT_LEVELS[3]))
    p <- p + annotate("text", x = min(pred$p) * 1.3, y = 1.09, hjust = 0, vjust = 1,
                      label = sub, size = text_size(BASE * 0.92),
                      family = FONT, colour = "grey25")
  }
  
  cat(sprintf("%-7s m = %.5g (95%% CI %.5g-%.5g) | R2 = %.4g | %d ASVs | %s\n",
              group_name, st$m, st$m_lower, st$m_upper, st$Rsqr, st$Richness,
              paste(sprintf("%s %.1f%%", c("sel","exc","neu"),
                            c(getp(CAT_LEVELS[1]), getp(CAT_LEVELS[2]), getp(CAT_LEVELS[3]))),
                    collapse = ", ")))
  
  list(plot = p, stats = st, data = pred, pct = pct)
}

res_summer <- run_ncm_for_group("Summer", show_y = TRUE)
res_winter <- run_ncm_for_group("Winter", show_y = FALSE)

# ==========================================================================
# 4. One shared legend
# ==========================================================================
legend_df <- data.frame(x = 1, y = 1,
                        Category = factor(CAT_LEVELS, levels = CAT_LEVELS))
p_legend <- ggplot(legend_df, aes(x = x, y = y, colour = Category)) +
  geom_point(size = point_size(POINT_DIAM_MM * 2.4)) +
  scale_colour_manual(values = CAT_COLS, breaks = CAT_LEVELS, limits = CAT_LEVELS) +
  coord_cartesian(xlim = c(10, 20), ylim = c(10, 20)) +   # points clipped away
  guides(colour = guide_legend(nrow = 1, title = NULL)) +
  theme_void(base_size = BASE, base_family = FONT) +
  theme(
    legend.position  = "bottom",
    legend.text      = element_text(size = BASE, colour = INK),
    legend.key       = element_rect(fill = "white", colour = NA),
    legend.key.size  = unit(BASE * 1.2, "pt"),
    legend.spacing.x = unit(3, "pt"),
    legend.margin    = margin(0, 0, 0, 0),
    plot.margin      = margin(0, 0, 0, 0)
  )

# heights c(1, 0): the legend row takes only the height of the legend itself
combined <- (res_summer$plot | res_winter$plot) / p_legend +
  plot_layout(heights = c(1, 0))

# ==========================================================================
# 5. Geometry from the page, then save
# ==========================================================================
ALLOW_YLAB <- 0.46; ALLOW_XLAB <- 0.42; ALLOW_LEG <- 0.30; ALLOW_TAG <- 0.12; PAD <- 0.10
panel_w <- (PAGE_W - ALLOW_YLAB - 0.12 - PAD) / 2
panel_h <- panel_w * PANEL_ASPECT
fig_w   <- PAGE_W
fig_h   <- panel_h + ALLOW_XLAB + ALLOW_LEG + ALLOW_TAG + PAD

cat(sprintf("\nCanvas %.2f x %.2f in | panel %.2f x %.2f in | type %g pt (true printed size)\n",
            fig_w, fig_h, panel_w, panel_h, BASE))
if (fig_h > PAGE_H) warning("Figure is taller than the page box; lower PANEL_ASPECT.")
cat("=============================================\n\n")

out_base <- file.path(output_dir, "Figure6")
tryCatch(
  ggsave(paste0(out_base, ".pdf"), combined, width = fig_w, height = fig_h,
         device = cairo_pdf, bg = "white"),
  error = function(e) {
    message("cairo_pdf failed (", conditionMessage(e), ") - falling back to pdf()")
    ggsave(paste0(out_base, ".pdf"), combined, width = fig_w, height = fig_h,
           device = "pdf", bg = "white")
  })
ggsave(paste0(out_base, ".png"), combined, width = fig_w, height = fig_h, dpi = 300, bg = "white")
ggsave(paste0(out_base, ".tiff"), combined, width = fig_w, height = fig_h,
       dpi = 300, compression = "lzw", bg = "white")

write_csv(res_summer$data, file.path(results_dir, "NCM_Summer_results.csv"))
write_csv(res_winter$data, file.path(results_dir, "NCM_Winter_results.csv"))
cnt <- function(r) { k <- table(factor(r$data$Category, levels = CAT_LEVELS))
  data.frame(n_selection = k[[1]], n_exclusion = k[[2]], n_neutral = k[[3]]) }
bind_rows(cbind(mutate(res_summer$stats, Season = "Summer"), cnt(res_summer)),
          cbind(mutate(res_winter$stats, Season = "Winter"), cnt(res_winter))) %>%
  select(Season, everything()) %>%
  write_csv(file.path(results_dir, "NCM_fit_statistics.csv"))

cat("Saved to:", output_dir, "\n")
