# ==============================================================================
# 40_bundle_analysis_xlsx.R
# Collect the network, centrality, triad and amplifier tables in
# analysis_bundle.xlsx.
# Depends on: 01_shared.R
# ==============================================================================
bootstrap_root <- local({
  source_file <- NULL
  for (i in rev(seq_len(sys.nframe()))) {
    ofile <- sys.frame(i)$ofile
    if (!is.null(ofile)) {
      source_file <- normalizePath(ofile, winslash = "/", mustWork = TRUE)
      break
    }
  }
  if (is.null(source_file)) getwd() else dirname(dirname(source_file))
})
source(file.path(bootstrap_root, "R", "01_shared.R"), chdir = TRUE)

suppressPackageStartupMessages({
  library(dplyr)
  library(openxlsx)
})

# ---------------------------------------------------------
# Helpers
# ---------------------------------------------------------
as_one_col_df <- function(x, colname = "value") {
  # Turn vectors / named vectors into a 1-col data frame while keeping names (base R only)
  v <- as.vector(x)
  
  if (is.null(names(x))) {
    out <- data.frame(v, stringsAsFactors = FALSE)
    names(out) <- colname
    return(out)
  }
  
  out <- data.frame(
    name = names(x),
    v = v,
    stringsAsFactors = FALSE
  )
  names(out)[names(out) == "v"] <- colname
  return(out)
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

# ---------------------------------------------------------
# Sanity checks (fail fast with clear messages)
# ---------------------------------------------------------
stopifnot(exists("CFG"))
stopifnot(exists("nodes"))
stopifnot(exists("g_hips"))

if (!exists("edges_used")) {
  stop("Object `edges_used` not found. It should be created in 01_shared.R / pipeline before bundling.")
}

ensure_dir(CFG$out_tables)

# ---------------------------------------------------------
# Create workbook
# ---------------------------------------------------------
wb <- createWorkbook()

# ---------------------------------------------------------
# Core inputs
# ---------------------------------------------------------
addWorksheet(wb, "nodes")
writeData(wb, "nodes", nodes)
freezePane(wb, "nodes", firstRow = TRUE)

addWorksheet(wb, "edges_used")
writeData(wb, "edges_used", edges_used)
freezePane(wb, "edges_used", firstRow = TRUE)

# ---------------------------------------------------------
# Core analysis outputs (compute ONCE)
# ---------------------------------------------------------
centrality_results <- analyze_centrality(g_hips) %>%
  left_join(nodes, by = "id")

triad_results <- triad_census(g_hips)
addWorksheet(wb, "centrality")
writeData(wb, "centrality", centrality_results)
freezePane(wb, "centrality", firstRow = TRUE)

# Triads: igraph returns a named vector of length 16 (classic directed triads)
triads_df <- as_one_col_df(triad_results, colname = "count")
# Keep a stable, explicit ordering when names exist
if ("name" %in% names(triads_df)) {
  triads_df <- triads_df %>% arrange(name)
}

addWorksheet(wb, "triads")
writeData(wb, "triads", triads_df)
freezePane(wb, "triads", firstRow = TRUE)

# Optional: amplifier counts
# ---------------------------------------------------------
if (!is.null(CFG$out_amp_rds) && file.exists(CFG$out_amp_rds)) {
  amp_tbl <- readRDS(CFG$out_amp_rds)
  addWorksheet(wb, "amp_counts")
  writeData(wb, "amp_counts", amp_tbl)
  freezePane(wb, "amp_counts", firstRow = TRUE)
}

# ---------------------------------------------------------
# Notes (helps SI/manuscript traceability)
# ---------------------------------------------------------
notes_tbl <- data.frame(
  item  = c(
    "bundle_version",
    "created_at",
    "nodes_n",
    "edges_rows_in_edges_used",
    "graph_edges_unique",
    "bundle_file"
  ),
  value = c(
    "20260224",
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    nrow(nodes),
    nrow(edges_used),
    igraph::gsize(g_hips),
    display_path(file.path(CFG$out_tables, "analysis_bundle.xlsx"))
  ),
  stringsAsFactors = FALSE
)

addWorksheet(wb, "notes")
writeData(wb, "notes", notes_tbl)
freezePane(wb, "notes", firstRow = TRUE)

# ---------------------------------------------------------
# Save (single output)
# ---------------------------------------------------------
bundle_path <- file.path(CFG$out_tables, "analysis_bundle.xlsx")
saveWorkbook(wb, bundle_path, overwrite = TRUE)

cat("Exported unified bundle:", display_path(bundle_path), "\n")
