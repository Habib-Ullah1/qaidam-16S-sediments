# Supplementary Figure S1: co-occurrence networks of summer (a) and winter (b) sediments.
# Inputs : data/derived/network/{summer,winter}/{edges,nodes,summary}
# Outputs: figures/supplementary/FigureS1.{pdf,png,tiff}, results/network_summary.tsv
# Needs ggraph (CRAN). Cleaned from Figures-updated/Scripts/Figure4-6.R (thesis Figure 4-6);
# only paths changed. Run from the repository root:  Rscript scripts/07b_network_FigureS1.R
# ==========================================================================
# Co-occurrence networks, Summer vs Winter (SpiecEasi) -- part 2, figure
# Replaces co-occurrence_part2.R. Part 1 is unchanged; run it first.
#
# LAYOUT REBUILD (legend was clipped, space poorly used)
#   A single-column legend of 22 phyla plus the degree keys needs about
#   6.65 in of height in a 6.8 in figure, so it overflowed and was cut off
#   at both ends. It also ate a quarter of the width while the panels were
#   squeezed and the summary table floated in white space.
#   Now: the legend runs along the BOTTOM in 5 rows x ~5 columns (1.4 in
#   tall, 8.1 in wide), which suits a landscape page, and the panels take
#   the full width. The summary table is gone -- its numbers are in each
#   panel's subtitle, where they belong.
#
# EARLIER FIXES, retained
#   [1] The "label only the top 10 hubs" filter never ran: labels <- V(g)$Genus
#       is unnamed, so names(labels) was NULL and the subset was a no-op.
#       Every named node got labelled (~40/panel). Fixed by naming the vector.
#   [2] The panels had independent node-size scales (Summer 5-20, Winter
#       4-16), so equal dot sizes meant different degrees. Now shared.
#   Type is built at final printed size; palette is distinct rather than
#   Set2 interpolated; NA relabelled "Unassigned"; summary read from part 1;
#   edge_density() replaces deprecated graph.density().
# ==========================================================================

library(tidyverse)
library(igraph)
library(ggraph)
library(patchwork)

# ==========================================================================
# 0. PAGE GEOMETRY AND TYPE -- the block you edit
# ==========================================================================
# A4 landscape, 25 mm margins = 10.2 x 6.9 in. This figure needs landscape.
# PAGE_H is 5.6 not 6.9: the network blob is about 0.82x the panel width, so a
# taller page just adds a dead band above the legend (measured at 1.38 in).
PAGE_W <- 10.0
PAGE_H <- 5.6
BASE   <- 9          # pt, true printed size of legend text
FONT   <- "Helvetica"
INK    <- "black"

N_LABELS   <- 10     # hub taxa labelled per panel
NODE_RANGE <- c(1.5, 5.8)   # drawn node diameter range
EDGE_ALPHA <- 0.18
# ggplot expands each panel by 5% per side by default, which met in the middle
# as 0.45 in of air between the two networks against 0.15 in outer margins.
PANEL_EXPAND <- 0.02
LEG_NROW   <- 5      # rows in the bottom legend; 4 is wider, 6 is taller
LAYOUT_SEED <- 42

# Set to e.g. 5 to lump phyla with fewer than 5 nodes (across both networks)
# into "Other phyla". 0 = keep every phylum, which is the current figure.
MIN_NODES_PHYLUM <- 0

base_dir   <- "data/derived/network"
summer_dir <- file.path(base_dir, "summer")
winter_dir <- file.path(base_dir, "winter")
out_path   <- "figures/supplementary"

# ==========================================================================
# 1. Load
# ==========================================================================
load_network <- function(edge_path, node_path) {
  edges <- read_tsv(edge_path, show_col_types = FALSE)
  nodes <- read_tsv(node_path, show_col_types = FALSE)
  g <- graph_from_data_frame(d = edges, vertices = nodes, directed = FALSE)
  V(g)$degree <- degree(g)
  ph <- V(g)$Phylum
  if (is.null(ph)) ph <- rep(NA_character_, vcount(g))
  ph <- trimws(as.character(ph))                 # stray whitespace splits levels
  ph[is.na(ph) | ph == "" | ph == "NA"] <- "Unassigned"
  V(g)$Phylum <- ph
  gn <- V(g)$Genus
  if (is.null(gn)) gn <- rep("", vcount(g))
  gn[is.na(gn)] <- ""
  V(g)$Genus <- trimws(gn)
  g
}

g_summer <- load_network(file.path(summer_dir, "edges.tsv"), file.path(summer_dir, "nodes.tsv"))
g_winter <- load_network(file.path(winter_dir, "edges.tsv"), file.path(winter_dir, "nodes.tsv"))

cat("\n================ DIAGNOSTICS ================\n")

# Optional lumping of rare phyla
if (MIN_NODES_PHYLUM > 0) {
  tallies <- table(c(V(g_summer)$Phylum, V(g_winter)$Phylum))
  rare <- names(tallies)[tallies < MIN_NODES_PHYLUM]
  rare <- setdiff(rare, "Unassigned")
  if (length(rare) > 0) {
    message("Lumping ", length(rare), " phyla with < ", MIN_NODES_PHYLUM,
            " nodes into 'Other phyla': ", paste(rare, collapse = ", "))
    V(g_summer)$Phylum[V(g_summer)$Phylum %in% rare] <- "Other phyla"
    V(g_winter)$Phylum[V(g_winter)$Phylum %in% rare] <- "Other phyla"
  }
}

# ==========================================================================
# 2. [1] Hub labels -- the fix
# ==========================================================================
label_top_nodes <- function(g, n = N_LABELS) {
  deg <- degree(g)
  top_nodes <- names(sort(deg, decreasing = TRUE))[seq_len(min(n, length(deg)))]
  labels <- V(g)$Genus
  names(labels) <- V(g)$name        # <-- WITHOUT THIS the filter below is a no-op
  blank <- is.na(labels) | trimws(labels) == ""
  fb <- V(g)$Feature.ID
  if (!is.null(fb)) labels[blank] <- fb[blank] else labels[blank] <- ""
  labels[is.na(labels)] <- ""
  labels[!grepl("^[A-Za-z]", labels)] <- ""     # drop hashes and codes
  labels[!(names(labels) %in% top_nodes)] <- ""
  unname(labels)
}

V(g_summer)$label <- label_top_nodes(g_summer)
V(g_winter)$label <- label_top_nodes(g_winter)
cat("Hub labels drawn -- Summer:", sum(V(g_summer)$label != ""),
    "| Winter:", sum(V(g_winter)$label != ""), "of", N_LABELS, "requested",
    "(fewer means some hubs had no usable genus name)\n")

# ==========================================================================
# 3. [2] Shared scales across BOTH panels
# ==========================================================================
deg_limits <- range(c(degree(g_summer), degree(g_winter)))
deg_breaks <- unique(round(pretty(deg_limits, n = 4)))
deg_breaks <- deg_breaks[deg_breaks >= deg_limits[1] & deg_breaks <= deg_limits[2]]
cat("Shared node-degree scale:", deg_limits[1], "-", deg_limits[2],
    "| breaks:", paste(deg_breaks, collapse = ", "), "\n")

phylum_levels <- sort(union(V(g_summer)$Phylum, V(g_winter)$Phylum))
tail_levels   <- intersect(c("Other phyla", "Unassigned"), phylum_levels)
phylum_levels <- c(setdiff(phylum_levels, tail_levels), tail_levels)

QUAL <- c("#4E79A7","#F28E2B","#E15759","#76B7B2","#59A14F","#EDC948","#B07AA1",
          "#FF9DA7","#9C755F","#86BCB6","#D37295","#A0CBE8","#FFBE7D","#8CD17D",
          "#F1CE63","#D4A6C8","#499894","#B6992D","#6F9BD1","#C66B4A","#A65628",
          "#5B8FA8","#E4A14B","#7FB069","#CE6A6B")
normal <- setdiff(phylum_levels, tail_levels)
cols <- if (length(normal) > length(QUAL)) {
  colorRampPalette(QUAL)(length(normal))
} else {
  QUAL[seq_along(normal)]
}
phylum_colors <- setNames(cols, normal)
if ("Other phyla" %in% phylum_levels) phylum_colors["Other phyla"] <- "#C8C8C8"
if ("Unassigned"  %in% phylum_levels) phylum_colors["Unassigned"]  <- "#8C8C8C"
stopifnot(!any(is.na(phylum_colors[phylum_levels])))
cat("Phyla in legend:", length(phylum_levels), "\n")

# ==========================================================================
# 4. Summary values -- from part 1, shown in the subtitles (no floating table)
# ==========================================================================
read_summary <- function(dir, g, season) {
  f <- file.path(dir, "summary.txt")
  if (file.exists(f)) {
    s <- suppressWarnings(read_tsv(f, show_col_types = FALSE))
    if (all(c("Samples", "Taxa") %in% names(s)) && nrow(s) >= 1) {
      return(tibble(Season = season, Samples = s$Samples[1], Taxa = s$Taxa[1],
                    Edges = ecount(g), Density = round(edge_density(g), 4)))
    }
  }
  warning(season, ": summary.txt not readable at '", f,
          "'. Sample count shown as NA -- re-run part 1.")
  tibble(Season = season, Samples = NA_integer_, Taxa = vcount(g),
         Edges = ecount(g), Density = round(edge_density(g), 4))
}
summary_tbl <- bind_rows(read_summary(summer_dir, g_summer, "Summer"),
                         read_summary(winter_dir, g_winter, "Winter"))
cat("\nSummary:\n"); print(as.data.frame(summary_tbl))

subtitle_for <- function(season) {
  r <- summary_tbl[summary_tbl$Season == season, ]
  sprintf("%s samples  |  %s taxa  |  %s edges  |  density %.4f",
          r$Samples, format(r$Taxa, big.mark = ","),
          format(r$Edges, big.mark = ","), r$Density)
}

# ==========================================================================
# 5. Panels
# ==========================================================================
plot_network <- function(g, season, tag) {
  set.seed(LAYOUT_SEED)
  ggraph(g, layout = "fr") +
    geom_edge_link(alpha = EDGE_ALPHA, colour = "grey65", edge_width = 0.18) +
    geom_node_point(aes(size = degree, fill = Phylum),
                    shape = 21, stroke = 0.18, colour = "black") +
    geom_node_text(aes(label = label), repel = TRUE,
                   size = BASE * 0.78 / (72.27 / 25.4),
                   family = FONT, fontface = "italic", colour = INK,
                   min.segment.length = 0, segment.size = 0.18,
                   box.padding = 0.18, max.overlaps = Inf, seed = LAYOUT_SEED) +
    scale_size_continuous(range = NODE_RANGE, name = "Node degree",
                          limits = deg_limits, breaks = deg_breaks) +
    scale_fill_manual(values = phylum_colors, breaks = phylum_levels,
                      limits = phylum_levels, name = "Phylum",
                      na.value = "grey70", drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = PANEL_EXPAND)) +
    scale_y_continuous(expand = expansion(mult = PANEL_EXPAND)) +
    labs(title = season, subtitle = subtitle_for(season), tag = tag) +
    theme_void(base_size = BASE, base_family = FONT) +
    theme(
      legend.position = "none",      # the legend is built ONCE, separately, below
      plot.title    = element_text(size = BASE * 1.15, face = "bold", hjust = 0.5,
                                   colour = INK, margin = margin(b = 1)),
      plot.subtitle = element_text(size = BASE * 0.85, hjust = 0.5,
                                   colour = "grey25", margin = margin(b = 3)),
      plot.tag      = element_text(size = BASE * 1.5, face = "bold", colour = INK),
      plot.tag.position = c(0, 1),
      plot.margin   = margin(2, 3, 2, 3)
    )
}

p_summer <- plot_network(g_summer, "Summer", "a")
p_winter <- plot_network(g_winter, "Winter", "b")

# ==========================================================================
# 6. The legend, built ONCE as its own plot
# ==========================================================================
# Earlier versions used plot_layout(guides = "collect"). Under ggplot2 >= 3.5
# (the guide system was rewritten there) patchwork failed to deduplicate the
# two panels' identical guides and drew the legend TWICE, so the combined
# block overflowed the page and was clipped at both ends. Collection is now
# removed entirely: the panels carry no legend, and a single dummy plot
# supplies the one legend. Duplication is impossible by construction, on any
# ggplot2 version.
#
# The dummy points sit at (0, 0) while the panel is clipped to (1, 2), so
# nothing is drawn -- only the legend survives.
legend_df <- data.frame(
  Phylum = factor(phylum_levels, levels = phylum_levels),
  degree = rep(deg_breaks, length.out = length(phylum_levels))
)

p_legend <- ggplot(legend_df, aes(x = 0, y = 0, fill = Phylum, size = degree)) +
  geom_point(shape = 21, stroke = 0.18, colour = "black") +
  scale_fill_manual(values = phylum_colors, breaks = phylum_levels,
                    limits = phylum_levels, name = "Phylum",
                    na.value = "grey70", drop = FALSE) +
  scale_size_continuous(range = NODE_RANGE, name = "Node degree",
                        limits = deg_limits, breaks = deg_breaks) +
  guides(
    fill = guide_legend(order = 1, nrow = LEG_NROW, byrow = FALSE,
                        title.position = "top",
                        override.aes = list(size = 2.4, stroke = 0.18)),
    size = guide_legend(order = 2, nrow = LEG_NROW, byrow = FALSE,
                        title.position = "top",
                        override.aes = list(fill = "grey75", stroke = 0.18))
  ) +
  coord_cartesian(xlim = c(1, 2), ylim = c(1, 2)) +
  theme_void(base_size = BASE, base_family = FONT) +
  theme(
    legend.position   = "bottom",
    legend.box        = "horizontal",
    legend.box.just   = "top",
    legend.title      = element_text(size = BASE, face = "bold", colour = INK),
    legend.text       = element_text(size = BASE * 0.95, colour = INK),
    legend.key        = element_rect(fill = "white", colour = NA),
    legend.key.size   = unit(BASE * 1.15, "pt"),
    legend.spacing.x  = unit(5, "pt"),
    legend.margin     = margin(0, 6, 0, 0),
    plot.margin       = margin(0, 0, 0, 0)
  )

# patchwork's `heights` divide the PANEL space only; a plot's legend is added
# on top of its panel. Giving the legend plot any panel height therefore
# inserted an invisible empty panel above the legend -- that was the ~0.85 in
# white band. Zero panel height: the legend row is exactly the legend.
LEG_FRAC <- 0
combined <- (p_summer | p_winter) / p_legend +
  plot_layout(heights = c(1, 0))

# ==========================================================================
# 7. Fit check, then save
# ==========================================================================
n_ph     <- length(phylum_levels)
leg_ncol <- ceiling(n_ph / LEG_NROW)
longest  <- max(nchar(phylum_levels))
leg_w    <- leg_ncol * (longest * BASE * 0.5 / 72 + 0.24) + 1.55   # + degree block
leg_h    <- LEG_NROW * (BASE * 1.15 / 72) + 0.20

cat(sprintf("\nCanvas %.2f x %.2f in | type %g pt | legend %d x %d, est %.2f x %.2f in\n",
            PAGE_W, PAGE_H, BASE, LEG_NROW, leg_ncol, leg_w, leg_h))
if (leg_w > PAGE_W) {
  warning("Legend needs about ", sprintf("%.2f", leg_w), " in of width but the page is ",
          PAGE_W, " in. Lower LEG_NROW to use more columns, shorten names, or set ",
          "MIN_NODES_PHYLUM to lump rare phyla.")
}
if (leg_h > PAGE_H * 0.32) {
  warning("Legend is ", sprintf("%.2f", leg_h), " in tall, over a third of the figure. ",
          "Raise LEG_NROW or set MIN_NODES_PHYLUM.")
}
if (PAGE_W < 9) {
  warning("PAGE_W is ", PAGE_W, " in. Two 500-node networks side by side are not ",
          "legible below about 9 in. Use a landscape page.")
}
cat("=============================================\n\n")

out_base <- file.path(out_path, "FigureS1")
tryCatch(
  ggsave(paste0(out_base, ".pdf"), combined, width = PAGE_W, height = PAGE_H,
         device = cairo_pdf, bg = "white"),
  error = function(e) {
    message("cairo_pdf failed (", conditionMessage(e), ") - falling back to pdf()")
    ggsave(paste0(out_base, ".pdf"), combined, width = PAGE_W, height = PAGE_H,
           device = "pdf", bg = "white")
  })
ggsave(paste0(out_base, ".png"), combined, width = PAGE_W, height = PAGE_H,
       dpi = 600, bg = "white")
ggsave(paste0(out_base, ".tiff"), combined, width = PAGE_W, height = PAGE_H,
       dpi = 600, compression = "lzw", bg = "white")

write_tsv(summary_tbl, file.path("results", "network_summary.tsv"))
cat("Saved to:", out_path, "\n")
cat("Built at final printed size -- place at 100% on a LANDSCAPE page.\n")