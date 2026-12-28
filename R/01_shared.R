# ==============================================================================
# 01_shared.R
# Load the nodes and edges, build the binary directed graph g_hips, and define
# the palettes, triad functions and centrality functions shared by other scripts.
# Duplicate source-target records are collapsed; edge_count keeps their number.
# Depends on: 00_config.R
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
source(file.path(bootstrap_root, "R", "00_config.R"), local = TRUE, chdir = TRUE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(igraph)
  library(openxlsx)
  library(readxl)
  library(janitor)
  library(scales)
  library(patchwork)
  library(ggrepel)
})

# ---------------------------------------------------------
# Palettes
# ---------------------------------------------------------
domain_colors <- c(
  MH = "#43978F",
  BI = "#c7c7c7",
  CH = "#a3cbe0",
  EN = "#649cc9",
  GH = "#e1585d",
  SO = "#8877b6",
  TL = "#f3dfb1",
  ET = "#FFB77F"
)

comparison_colors <- c(
  "All"     = "#456990",
  "Only_MH" = "#48C0AA",
  "No_MH"   = "#EF767A",
  "neutral" = "#4682B4"
)

# ---------------------------------------------------------
# Null ensembles: internal code -> manuscript label, in manuscript order
# (docs/null_models.md). Workbooks keep the internal codes.
# ---------------------------------------------------------
NULL_ENSEMBLE_LABELS <- c(
  A  = "Deg",
  N3 = "Deg+Mix",
  C  = "Deg+Rec",
  D  = "Deg+Mix+Rec",
  B  = "NodeDom"
)

# ---------------------------------------------------------
# Helpers
# ---------------------------------------------------------
save_fig <- function(filename, plot, width, height, dpi = 300, ...) {
  ggsave(
    filename = file.path(CFG$out_figs, filename),
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    ...
  )
}

# Stop with the name of the producing script when a cached input is missing.
require_input <- function(path, producer) {
  if (!file.exists(path)) {
    stop("Missing input ", display_path(path), ". Run ", producer, " first.", call. = FALSE)
  }
  path
}

safe_read_csv <- function(path) {
  readr::read_csv(
    path,
    locale = readr::locale(encoding = "UTF-8"),
    guess_max = 100000,
    show_col_types = FALSE
  )
}

get_col <- function(df, col, fallback) {
  if (col %in% names(df)) df[[col]] else fallback
}

gini_coefficient <- function(x) {
  x <- sort(x[!is.na(x) & x > 0])
  n <- length(x)
  if (n == 0) return(NA_real_)
  sum((2 * seq_along(x) - n - 1) * x) / (n * sum(x))
}

# percent_label helper (for quadrant plots)
percent_label <- function(q, quadrant_summary) {
  if (missing(quadrant_summary) || is.null(quadrant_summary)) return("")
  if (!all(c("quadrant", "percentage") %in% names(quadrant_summary))) return("")
  p <- quadrant_summary$percentage[quadrant_summary$quadrant == q]
  if (length(p) == 0) "" else paste0(" (", p, "%)")
}

# ---------------------------------------------------------
# Edge normalization / aggregation
# ---------------------------------------------------------
# normalize_cols: standardise to (src,dst,weight,polarity,evidence)
normalize_cols <- function(edges_df) {
  edges_df <- edges_df %>%
    dplyr::rename_with(
      .fn = ~dplyr::case_when(
        .x %in% c("from", "source") ~ "src",
        .x %in% c("to",   "target") ~ "dst",
        TRUE ~ .x
      ),
      .cols = dplyr::any_of(c("from","to","source","target"))
    )
  
  if (!("src" %in% names(edges_df)) || !("dst" %in% names(edges_df))) {
    stop("normalize_cols(): edges must contain (from,to) or (source,target) or (src,dst)")
  }
  if (!("weight"   %in% names(edges_df))) edges_df$weight <- 1
  if (!("polarity" %in% names(edges_df))) edges_df$polarity <- 0
  if (!("evidence" %in% names(edges_df))) edges_df$evidence <- NA_character_
  
  edges_df %>%
    dplyr::mutate(
      src = as.character(.data$src),
      dst = as.character(.data$dst),
      weight = suppressWarnings(as.numeric(.data$weight)),
      polarity = suppressWarnings(as.numeric(.data$polarity)),
      evidence = as.character(.data$evidence),
      weight = dplyr::if_else(is.na(.data$weight), 1, .data$weight),
      polarity = dplyr::if_else(is.na(.data$polarity), 0, .data$polarity)
    )
}

# normalize_edges: alias for normalize_cols
normalize_edges <- function(df) normalize_cols(df)

aggregate_multiedges <- function(df) {
  df %>%
    dplyr::group_by(src, dst) %>%
    dplyr::summarise(
      weight = sum(weight, na.rm = TRUE),
      pol_sum = sum(polarity * weight, na.rm = TRUE),
      evidence = paste0(unique(na.omit(evidence)), collapse = "; "),
      .groups = "drop"
    ) %>%
    dplyr::mutate(polarity = dplyr::case_when(pol_sum > 0 ~ 1L, pol_sum < 0 ~ -1L, TRUE ~ 0L)) %>%
    dplyr::select(src, dst, weight, polarity, evidence)
}

# Build graph (kept for compatibility; enforces binary edges by default via later step)
build_graph <- function(nodes_df, edges_df, w_min = 0) {
  ed <- normalize_cols(edges_df) %>%
    dplyr::mutate(weight = pmax(as.numeric(.data$weight), 0)) %>%
    dplyr::filter(.data$weight >= w_min) %>%
    aggregate_multiedges() %>%
    dplyr::mutate(
      edge_count = weight,   # store frequency
      weight = 1             # enforce binary edges
    )
  
  if (!("id" %in% names(nodes_df)) && ("name" %in% names(nodes_df))) {
    nodes_df <- dplyr::rename(nodes_df, id = name)
  }
  if (!("id" %in% names(nodes_df))) stop("build_graph(): nodes must contain column 'id'")
  
  g <- igraph::graph_from_data_frame(
    d = ed %>% dplyr::rename(from = src, to = dst),
    vertices = nodes_df %>% dplyr::mutate(id = as.character(.data$id)),
    directed = TRUE
  )
  
  igraph::E(g)$weight <- ed$weight           # all 1s (binary)
  igraph::E(g)$edge_count <- ed$edge_count   # frequency (not used in analysis)
  igraph::E(g)$sign <- ed$polarity
  igraph::E(g)$evidence <- ed$evidence
  
  if ("domain" %in% names(nodes_df)) {
    igraph::V(g)$domain <- nodes_df$domain[match(igraph::V(g)$name, nodes_df$id)]
  }
  g
}

# ---------------------------------------------------------
# Load inputs: nodes + edges, then build g_hips + edges_used
# ---------------------------------------------------------
nodes <- readxl::read_excel(CFG$nodes_xlsx, sheet = 1) |> janitor::clean_names()
edges <- readxl::read_excel(CFG$edges_xlsx, sheet = 1) |> janitor::clean_names()

if (!("id" %in% names(nodes))) stop("nodes file must contain column: id")
if (!("domain" %in% names(nodes))) stop("nodes file must contain column: domain")

nodes <- nodes %>%
  dplyr::mutate(
    id = as.character(id),
    domain = as.character(domain)
  )

domain_levels <- c("MH","BI","CH","EN","GH","SO","TL","ET")
nodes$domain <- factor(as.character(nodes$domain), levels = domain_levels)

if (!("label_en" %in% names(nodes))) nodes$label_en <- nodes$id

edges_norm <- normalize_edges(edges)

# Aggregate duplicates to unique directed edges, then enforce binary edges for analysis
edges_used <- aggregate_multiedges(edges_norm) %>%
  dplyr::mutate(
    edge_count = weight,  # frequency of records (kept as metadata)
    weight = 1            # enforce binary edges
  )

missing_ids <- setdiff(unique(c(edges_used$src, edges_used$dst)), nodes$id)
if (length(missing_ids) > 0) {
  stop("Edges reference unknown node IDs (first 20): ", paste(head(missing_ids, 20), collapse = ", "))
}

g_hips <- igraph::graph_from_data_frame(
  d = edges_used %>% dplyr::rename(from = src, to = dst),
  vertices = nodes %>%
    dplyr::select(id, label_en, domain) %>%
    dplyr::rename(name = id),
  directed = TRUE
)

# Edge attributes
igraph::E(g_hips)$weight      <- edges_used$weight        # all 1s (binary)
igraph::E(g_hips)$edge_count  <- edges_used$edge_count    # frequency (not used in analysis)
igraph::E(g_hips)$sign        <- edges_used$polarity
igraph::E(g_hips)$evidence    <- edges_used$evidence

# Safety: ensure no multi-edges/loops slipped in
g_hips <- igraph::simplify(
  g_hips,
  remove.multiple = TRUE,
  remove.loops = TRUE,
  edge.attr.comb = "first"
)

mh_node_ids <- nodes %>%
  dplyr::filter(grepl("^MH", as.character(domain))) %>%
  dplyr::pull(id) %>%
  as.character()

# ---------------------------------------------------------
# Shared triad definitions / helpers
# ---------------------------------------------------------
TRIAD_NAMES <- c(
  "003","012","102",
  "021D","021U","021C",
  "111D","111U",
  "030T","030C",
  "201",
  "120D","120U","120C",
  "210","300"
)

DISCONNECTED_TRIAD_NAMES <- c("003", "012", "102")
CONNECTED_TRIAD_NAMES <- setdiff(TRIAD_NAMES, DISCONNECTED_TRIAD_NAMES)

count_connected_triads_undirected <- function(g_undirected) {
  n_nodes <- igraph::vcount(g_undirected)
  if (n_nodes < 3) return(0)

  deg <- igraph::degree(g_undirected)
  wedges <- sum(choose(as.numeric(deg), 2))
  triangles <- sum(igraph::count_triangles(g_undirected)) / 3

  as.integer(wedges - 2L * triangles)
}

summarize_connected_triads_with_mh <- function(g, mh_ids = mh_node_ids) {
  stopifnot(igraph::is_directed(g))

  g_undirected <- igraph::as_undirected(g, mode = "collapse")
  g_undirected <- igraph::simplify(
    g_undirected,
    remove.multiple = TRUE,
    remove.loops = TRUE,
    edge.attr.comb = "first"
  )

  vertex_names <- as.character(igraph::V(g_undirected)$name)
  mh_ids <- intersect(as.character(mh_ids), vertex_names)
  non_mh_ids <- setdiff(vertex_names, mh_ids)

  n_nodes <- length(vertex_names)
  total_possible <- choose(n_nodes, 3)
  connected_total <- count_connected_triads_undirected(g_undirected)

  g_non_mh <- igraph::induced_subgraph(
    g_undirected,
    vids = non_mh_ids
  )
  connected_non_mh_total <- count_connected_triads_undirected(g_non_mh)
  connected_with_mh_total <- connected_total - connected_non_mh_total

  summary_tbl <- tibble::tibble(
    total_possible_triads = total_possible,
    connected_triads_count = connected_total,
    connected_triads_pct_of_all = connected_total / total_possible,
    connected_triads_with_mh_count = connected_with_mh_total,
    connected_triads_with_mh_pct_of_all = connected_with_mh_total / total_possible,
    connected_triads_with_mh_pct_of_connected = dplyr::if_else(
      connected_total > 0,
      connected_with_mh_total / connected_total,
      NA_real_
    ),
    mh_nodes_n = length(mh_ids),
    non_mh_nodes_n = length(non_mh_ids)
  )

  list(summary = summary_tbl)
}

# ---------------------------------------------------------
# Centrality (paper core): analyze_centrality()
# --------------------------------------------------------- 
analyze_centrality <- function(g) {
  hits_res <- igraph::hits_scores(g, weights = NULL)
  tibble::tibble(
    id = igraph::V(g)$name,
    in_degree  = igraph::degree(g, mode = "in"),
    out_degree = igraph::degree(g, mode = "out"),
    page_rank  = igraph::page_rank(g, directed = TRUE, damping = 0.85, weights = NULL)$vector,
    betweenness = igraph::betweenness(g, directed = TRUE, weights = NULL, normalized = TRUE),
    closeness   = igraph::closeness(g, mode = "all", normalized = TRUE, weights = NULL),
    authority_score = hits_res$authority,
    hub_score       = hits_res$hub
  )
}

# BH adjustment for the 10 technological relay tests in Table S8.
tl_relay_q10 <- function(all_chains, mh_chains) {
  stopifnot(nrow(all_chains) == 5L, nrow(mh_chains) == 5L,
            !anyDuplicated(all_chains$model), setequal(all_chains$model, mh_chains$model))
  p <- c(all_chains$p_empirical, mh_chains$p_empirical)
  stopifnot(length(p) == 10L, all(is.finite(p)), all(p >= 0 & p <= 1))
  q <- p.adjust(p, method = "BH")
  list(all = q[1:5], mh = q[6:10])
}
