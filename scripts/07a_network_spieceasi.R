#!/usr/bin/env Rscript
# Co-occurrence networks (SpiecEasi, MB, StARS) per campaign, 13 sediment samples.
# Inputs : data/qiime2/feature-table_sediments.tsv, data/qiime2/taxonomy_GTDB.tsv,
#          data/metadata/sample_metadata.tsv
# Outputs: data/derived/network/{Summer,Winter}/{edges.tsv,nodes.tsv,summary.txt}
# Cleaned from re-analysis/R-Analysis/co-occurrence/co-occurrence_part1.R: only the
# input/output paths and column names were changed; all settings are as published.
# Run:  Rscript scripts/07a_network_spieceasi.R  (from any folder)

# Work from the repository root, wherever the script is started from
local({
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 1) setwd(normalizePath(file.path(dirname(f), "..")))
  else if (basename(getwd()) == "scripts") setwd("..")
})
suppressPackageStartupMessages({
  pkgs <- c("readr","dplyr","tidyr","stringr","phyloseq","SpiecEasi","igraph","tibble","purrr")
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) stop(sprintf("Package '%s' is not installed.", p))
    library(p, character.only = TRUE)
  }
})

message("==> Starting co-occurrence network pipeline")

# ---- Config ----
otu_file <- "data/qiime2/feature-table_sediments.tsv"
tax_file <- "data/qiime2/taxonomy_GTDB.tsv"
metadata_file <- "data/metadata/sample_metadata.tsv"
out_dir <- "data/derived/network"

# Filtering to stabilize network estimation
min_prevalence   <- 0.10   # retain taxa present in >= 10% of samples per season
min_total_abund  <- 50     # retain taxa with total counts >= 50 per season

# Safe-mode SpiecEasi settings
safe_topN        <- 500    # if > 0 and ntaxa > topN, keep topN taxa by abundance (per season)
safe_method_main <- "mb"   # primary method: "mb" or "glasso"
safe_method_fallback <- "glasso" # fallback if primary fails
safe_nlambda     <- 10     # fewer lambda steps than default to reduce memory pressure
safe_repnum      <- 5      # fewer subsamples for stability and speed
safe_thresh      <- 0.05
safe_lambda_min_ratio <- 1e-2
seed <- 42

# ---- Helpers ----
dir_create <- function(path) if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
clean_id <- function(x) { x <- trimws(x); gsub("\\s+","",x) }
stop_if <- function(cond, msg) if (cond) stop(msg, call. = FALSE)

parse_taxon <- function(taxon_str) {
  ranks <- c("Kingdom","Phylum","Class","Order","Family","Genus","Species")
  if (is.na(taxon_str) || identical(taxon_str, "")) {
    return(as_tibble_row(setNames(as.list(rep(NA_character_, length(ranks))), ranks)))
  }
  parts <- str_split(taxon_str, ";", simplify = TRUE)
  parts <- gsub("^[dkpcofgs]__", "", parts)
  parts[parts == ""] <- NA
  length(parts) <- length(ranks)
  as_tibble_row(setNames(as.list(parts), ranks))
}

# ---- Check files ----
stop_if(!file.exists(otu_file),  sprintf("Missing file: %s", otu_file))
stop_if(!file.exists(tax_file),  sprintf("Missing file: %s", tax_file))
stop_if(!file.exists(metadata_file), sprintf("Missing file: %s", metadata_file))

# ---- Read taxonomy (hash IDs) ----
tax_raw_tbl <- readr::read_tsv(
  tax_file,
  col_types = cols(
    ASV_ID = col_character(),
    Taxon        = col_character(),
    Confidence   = col_double()
  ),
  show_col_types = FALSE
) %>%
  rename(Feature.ID = ASV_ID) %>%
  mutate(
    Feature.ID = clean_id(Feature.ID),
    Taxon = if_else(is.na(Taxon), "", Taxon)
  )
stop_if(anyDuplicated(tax_raw_tbl$Feature.ID) > 0, "Duplicate Feature.ID in taxonomy.")

tax_ranks_tbl <- tax_raw_tbl %>%
  mutate(parsed = purrr::map(Taxon, parse_taxon)) %>%
  unnest(parsed)

tax_mat_df <- tax_ranks_tbl %>%
  select(Feature.ID, Kingdom, Phylum, Class, Order, Family, Genus, Species) %>%
  mutate(across(-Feature.ID, ~ replace_na(as.character(.), ""))) %>%
  as.data.frame(stringsAsFactors = FALSE)

# ---- Read OTU table (hash IDs; sample columns are C1..H6) ----
otu_tbl <- readr::read_tsv(
  otu_file,
  col_types = cols(.default = col_double(), ASV_ID = col_character()),
  show_col_types = FALSE
) %>%
  rename(Feature.ID = ASV_ID) %>%
  mutate(Feature.ID = clean_id(Feature.ID))
stop_if(anyDuplicated(otu_tbl$Feature.ID) > 0, "Duplicate Feature.ID in OTU table.")
stop_if(ncol(otu_tbl) < 2, "Feature table has no sample columns.")

# Clean sample colnames
sample_cols <- setdiff(colnames(otu_tbl), "Feature.ID")
clean_sample_cols <- clean_id(sample_cols)
colnames(otu_tbl)[match(sample_cols, colnames(otu_tbl))] <- clean_sample_cols

# Convert to data.frame to avoid tibble rowname warnings
otu_df <- as.data.frame(otu_tbl, stringsAsFactors = FALSE)
row.names(otu_df) <- otu_df$Feature.ID

# ---- Align OTU ↔ taxonomy by hash IDs ----
common_ids <- intersect(otu_df$Feature.ID, tax_mat_df$Feature.ID)
stop_if(length(common_ids) == 0, "No matching Feature.ID between OTU table and taxonomy. Check headers/whitespace.")

otu_df <- otu_df[otu_df$Feature.ID %in% common_ids, , drop = FALSE]
tax_mat_df <- tax_mat_df[tax_mat_df$Feature.ID %in% common_ids, , drop = FALSE]
tax_mat_df <- tax_mat_df[match(otu_df$Feature.ID, tax_mat_df$Feature.ID), , drop = FALSE]
stop_if(!identical(otu_df$Feature.ID, tax_mat_df$Feature.ID), "Failed to align OTU and taxonomy order.")

# ---- Build phyloseq ----
otu_mat <- as.matrix(otu_df[, setdiff(colnames(otu_df),"Feature.ID"), drop = FALSE])
mode(otu_mat) <- "numeric"
colnames(otu_mat) <- clean_id(colnames(otu_mat))

tax_mat <- as.matrix(tax_mat_df[, setdiff(colnames(tax_mat_df),"Feature.ID"), drop = FALSE])
row.names(tax_mat) <- tax_mat_df$Feature.ID

otu_tab <- phyloseq::otu_table(otu_mat, taxa_are_rows = TRUE)
tax_tab <- phyloseq::tax_table(tax_mat)
ps <- phyloseq::phyloseq(otu_tab, tax_tab)

# ---- Read metadata and align samples ----
metadata_tbl <- readr::read_tsv(metadata_file, show_col_types = FALSE)
stop_if(!("SampleID" %in% names(metadata_tbl)), "Metadata missing 'SampleID'.")
stop_if(!("Season" %in% names(metadata_tbl)),   "Metadata missing 'Season'.")

# Sediment samples only
metadata_tbl <- metadata_tbl %>%
  dplyr::filter(Type == "Sediment") %>%
  dplyr::mutate(SampleID = clean_id(as.character(SampleID)))

metadata_df <- metadata_tbl %>%
  mutate(
    Season = factor(Season)
  ) %>%
  as.data.frame(stringsAsFactors = FALSE)

otu_samples <- phyloseq::sample_names(ps)
meta_samples <- metadata_df$SampleID

in_otu_not_meta <- setdiff(otu_samples, meta_samples)
in_meta_not_otu <- setdiff(meta_samples, otu_samples)
message(sprintf("Sample count: OTU=%d, metadata=%d", length(otu_samples), length(meta_samples)))
if (length(in_otu_not_meta)) message("In OTU but not metadata: ", paste(in_otu_not_meta, collapse = ", "))
if (length(in_meta_not_otu)) message("In metadata but not OTU: ", paste(in_meta_not_otu, collapse = ", "))

common_samples <- intersect(otu_samples, meta_samples)
stop_if(length(common_samples) == 0, "No overlapping sample IDs between OTU table and metadata.")

# Prune and reorder
ps <- phyloseq::prune_samples(common_samples, ps)
metadata_df <- metadata_df[metadata_df$SampleID %in% common_samples, , drop = FALSE]
metadata_df <- metadata_df[match(phyloseq::sample_names(ps), metadata_df$SampleID), , drop = FALSE]
stop_if(!identical(phyloseq::sample_names(ps), metadata_df$SampleID), "Failed to reorder metadata to match OTU samples.")

row.names(metadata_df) <- metadata_df$SampleID
metadata_for_ps <- metadata_df[, setdiff(colnames(metadata_df), "SampleID"), drop = FALSE]
phyloseq::sample_data(ps) <- phyloseq::sample_data(metadata_for_ps)

# ---- Filtering for network stability ----
filter_ps_for_network <- function(ps_in, min_prev, min_total) {
  x <- ps_in
  prev <- apply(phyloseq::otu_table(x), 1, function(v) sum(v > 0) / length(v))
  keep_prev <- names(prev)[prev >= min_prev]
  x <- phyloseq::prune_taxa(keep_prev, x)
  tot <- phyloseq::taxa_sums(x)
  keep_tot <- names(tot)[tot >= min_total]
  phyloseq::prune_taxa(keep_tot, x)
}

# ---- SpiecEasi runner ----
run_spieceasi <- function(ps_in, season, out_base, seed) {
  dir_create(out_base)
  stop_if(phyloseq::nsamples(ps_in) < 4, sprintf("Too few samples (%d) for season '%s'.", phyloseq::nsamples(ps_in), season))

  # Base filtering
  ps_f <- filter_ps_for_network(ps_in, min_prevalence, min_total_abund)

  # Optional top-N cap to avoid huge crashes
  if (is.numeric(safe_topN) && safe_topN > 0 && phyloseq::ntaxa(ps_f) > safe_topN) {
    keep_taxa <- names(sort(phyloseq::taxa_sums(ps_f), decreasing = TRUE))[1:safe_topN]
    ps_f <- phyloseq::prune_taxa(keep_taxa, ps_f)
    message(sprintf("Season %s: capped to top %d taxa by abundance (from %d).", season, safe_topN, phyloseq::ntaxa(ps_in)))
  }

  message(sprintf("Season %s: samples=%d, taxa=%d after filtering", season, phyloseq::nsamples(ps_f), phyloseq::ntaxa(ps_f)))
  stop_if(phyloseq::ntaxa(ps_f) < 5, sprintf("Too few taxa (%d) after filtering for '%s'.", phyloseq::ntaxa(ps_f), season))

  # Build matrix and sanity checks
  mat <- as.matrix(phyloseq::otu_table(ps_f))
  if (!phyloseq::taxa_are_rows(ps_f)) mat <- t(mat)
  stop_if(anyNA(mat), "OTU matrix contains NA.")
  stop_if(!all(is.finite(mat)), "OTU matrix contains non-finite values.")
  message(sprintf("   - Matrix dims: %d taxa x %d samples", nrow(mat), ncol(mat)))

  # Helper to run SpiecEasi with chosen method
  run_once <- function(method) {
    set.seed(seed)
    SpiecEasi::spiec.easi(
      mat,
      method = method,
      lambda.min.ratio = safe_lambda_min_ratio,
      nlambda = safe_nlambda,
      pulsar.params = list(rep.num = safe_repnum, thresh = safe_thresh, seed = seed),
      sel.criterion = "stars"
    )
  }

  # Try main method, then fallback if needed
  se <- tryCatch({
    message(sprintf("   - Running SpiecEasi (method=%s, nlambda=%d, rep.num=%d)", safe_method_main, safe_nlambda, safe_repnum))
    run_once(safe_method_main)
  }, error = function(e) {
    message(sprintf("   ! SpiecEasi error with method=%s: %s", safe_method_main, e$message))
    NULL
  })

  if (is.null(se) && safe_method_fallback != safe_method_main) {
    se <- tryCatch({
      message(sprintf("   - Retrying with fallback method=%s", safe_method_fallback))
      run_once(safe_method_fallback)
    }, error = function(e) {
      message(sprintf("   ! Fallback method failed: %s", e$message))
      NULL
    })
  }

  if (is.null(se)) {
    message(sprintf("   SpiecEasi failed for season %s. Skipping export.", season))
    return(invisible(NULL))
  }

  # Build igraph and export
  ig <- SpiecEasi::adj2igraph(SpiecEasi::getRefit(se), vertex.attr = list(name = phyloseq::taxa_names(ps_f)))

  ed <- if (igraph::ecount(ig) > 0) {
    out <- igraph::as_data_frame(ig, what = "edges")
    out$weight <- igraph::E(ig)$weight
    out
  } else {
    tibble::tibble(from = character(), to = character(), weight = numeric())
  }

  taxa <- igraph::V(ig)$name
  tax_df <- as.data.frame(phyloseq::tax_table(ps_f), stringsAsFactors = FALSE)
  tax_df$Feature.ID <- row.names(tax_df)
  nodes <- dplyr::filter(tax_df, Feature.ID %in% taxa) %>%
    dplyr::select(Feature.ID, Kingdom, Phylum, Class, Order, Family, Genus, Species)

  summ <- tibble::tibble(
    Season = season,
    Samples = phyloseq::nsamples(ps_f),
    Taxa = phyloseq::ntaxa(ps_f),
    Edges = nrow(ed),
    Density = if (phyloseq::ntaxa(ps_f) > 1) (2 * nrow(ed)) / (phyloseq::ntaxa(ps_f) * (phyloseq::ntaxa(ps_f) - 1)) else 0
  )

  readr::write_tsv(ed,    file.path(out_base, "edges.tsv"))
  readr::write_tsv(nodes, file.path(out_base, "nodes.tsv"))
  readr::write_tsv(summ,  file.path(out_base, "summary.txt"))
  message(sprintf("   - Saved outputs to %s", normalizePath(out_base, winslash = "/")))
  invisible(list(se = se, ig = ig, edges = ed, nodes = nodes, summary = summ, ps = ps_f))
}

# ---- Split by Season and run ----
dir_create(out_dir)
seasons <- sort(unique(as.character(phyloseq::sample_data(ps)$Season)))
stop_if(length(seasons) == 0, "No Season levels found in metadata.")
for (s in seasons) {
  ps_s <- phyloseq::subset_samples(ps, Season == s)
  ps_s <- phyloseq::prune_samples(phyloseq::sample_names(ps_s), ps_s) # drop potential NAs
  if (phyloseq::nsamples(ps_s) == 0) {
    message(sprintf("Skipping '%s' (0 samples).", s))
    next
  }
  run_spieceasi(ps_s, s, file.path(out_dir, tolower(s)), seed)
}

message("==> Done.")
