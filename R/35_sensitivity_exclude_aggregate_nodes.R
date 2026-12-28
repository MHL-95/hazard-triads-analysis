# ==============================================================================
# 35_sensitivity_exclude_aggregate_nodes.R
# Repeat the census comparison without the eight domain aggregate nodes.
# Outputs: outputs/tables/sensitivity_exclude_aggregate_nodes.xlsx
#          outputs/figures/sensitivity_exclude_aggregate_nodes_triad_compare.png
# Depends on: 00_config.R, 01_shared.R, R/31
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
source(file.path(bootstrap_root, "R", "00_config.R"), chdir = TRUE)
source(file.path(CFG$r_dir, "01_shared.R"), chdir = TRUE)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(igraph)
  library(openxlsx)
  library(ggplot2)
  library(scales)
})

set.seed(as.integer(CFG$seed))

N_NULL <- as.integer(CFG$n_random)
NITER_DEGSEQ_FACTOR <- 10L
SWAPS_PER_EDGE <- 20L
ALLOW_SELF_LOOPS <- FALSE
ALLOW_MULTI_EDGES <- FALSE
NULLB_RETRY_MAX <- 30L

out_xlsx <- file.path(CFG$out_tables, "sensitivity_exclude_aggregate_nodes.xlsx")
out_png <- file.path(CFG$out_figs, "sensitivity_exclude_aggregate_nodes_triad_compare.png")
cache_deg <- file.path(CFG$out_cache, sprintf("triads_null_matrix_no_aggregate_degrewire_%d.rds", N_NULL))
cache_dom <- file.path(CFG$out_cache, sprintf("triads_null_matrix_no_aggregate_domainmix_validated_%d.rds", N_NULL))

aggregate_nodes <- nodes %>%
  filter(.data$type == "Several Hazards") %>%
  mutate(id = as.character(.data$id)) %>%
  select(id, label_en, domain)

if (nrow(aggregate_nodes) != 8L) {
  stop("Expected 8 aggregate nodes with type == 'Several Hazards', found ", nrow(aggregate_nodes))
}

keep_ids <- setdiff(V(g_hips)$name, aggregate_nodes$id)
g_noagg <- induced_subgraph(g_hips, vids = keep_ids)

centrality_tbl <- function(g) {
  tibble(
    id = V(g)$name,
    in_degree = degree(g, mode = "in"),
    out_degree = degree(g, mode = "out"),
    total_degree = degree(g, mode = "all"),
    page_rank = page_rank(g, directed = TRUE)$vector,
    betweenness = betweenness(g, directed = TRUE, normalized = TRUE),
    closeness = closeness(g, mode = "out", normalized = TRUE),
    authority_score = authority_score(g)$vector,
    hub_score = hub_score(g)$vector,
    domain = as.character(V(g)$domain)
  )
}

component_summary <- function(g, scenario) {
  wc <- components(g, mode = "weak")
  sc <- components(g, mode = "strong")
  tibble(
    scenario = scenario,
    nodes = vcount(g),
    edges = ecount(g),
    weak_components = wc$no,
    largest_weak_n = max(wc$csize),
    largest_weak_pct = max(wc$csize) / vcount(g),
    strong_components = sc$no,
    largest_strong_n = max(sc$csize),
    largest_strong_pct = max(sc$csize) / vcount(g)
  )
}

quadrant_summary <- function(g, scenario) {
  cent <- centrality_tbl(g)
  med_in <- median(cent$in_degree, na.rm = TRUE)
  med_out <- median(cent$out_degree, na.rm = TRUE)
  qnodes <- cent %>%
    mutate(
      quadrant = case_when(
        in_degree <= med_in & out_degree > med_out ~ "Initiators",
        in_degree > med_in & out_degree > med_out ~ "Transmitters",
        in_degree > med_in & out_degree <= med_out ~ "Receivers",
        TRUE ~ "Isolates"
      )
    )
  qtab <- qnodes %>%
    count(quadrant, name = "n") %>%
    mutate(
      scenario = scenario,
      pct = n / sum(n),
      median_in = med_in,
      median_out = med_out
    ) %>%
    select(scenario, quadrant, n, pct, median_in, median_out)
  xt <- table(qnodes$quadrant, qnodes$domain)
  chi <- suppressWarnings(chisq.test(xt))
  n <- sum(xt)
  cramers_v <- sqrt(as.numeric(chi$statistic) / (n * (min(dim(xt)) - 1)))
  list(
    nodes = qnodes,
    summary = qtab,
    chi = tibble(
      scenario = scenario,
      statistic = as.numeric(chi$statistic),
      df = as.integer(chi$parameter),
      p_value = as.numeric(chi$p.value),
      cramers_v = cramers_v,
      n = n
    )
  )
}

triad_summary <- function(g, scenario) {
  v <- as.numeric(triad_census(g))
  names(v) <- TRIAD_NAMES
  total_possible <- choose(vcount(g), 3)
  connected_total <- sum(v[CONNECTED_TRIAD_NAMES])
  cascade_total <- sum(v[c("021D", "021U", "021C")])
  mh_ids <- V(g)$name[as.character(V(g)$domain) == "MH"]
  connected_mh <- summarize_connected_triads_with_mh(g, mh_ids = mh_ids)$summary
  tibble(
    scenario = scenario,
    nodes = vcount(g),
    total_possible_triads = total_possible,
    connected_triads = connected_total,
    connected_pct_all = connected_total / total_possible,
    cascade_021_total = cascade_total,
    cascade_021_pct_connected = cascade_total / connected_total,
    connected_triads_with_mh = connected_mh$connected_triads_with_mh_count,
    connected_triads_with_mh_pct_connected = connected_mh$connected_triads_with_mh_pct_of_connected
  )
}

triad_counts_tbl <- function(g, scenario) {
  v <- as.numeric(triad_census(g))
  names(v) <- TRIAD_NAMES
  tibble(scenario = scenario, triad = TRIAD_NAMES, count = as.numeric(v))
}

# Load the NodeDom functions without running the full-network analysis.
nodedom <- new.env()
nodedom$triad_names <- TRIAD_NAMES
nodedom_functions <- c(
  "edge_key", "build_edge_set", "edge_exists", "edge_add", "edge_remove",
  "domain_bucket_id", "get_working_edges", "make_buckets", "nullB_one",
  "generate_domainmix_null"
)
for (expr in parse(file.path(CFG$r_dir, "31_triad_null_zscore.R"))) {
  if (is.call(expr) && identical(expr[[1]], quote(`<-`)) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% nodedom_functions) {
    eval(expr, envir = nodedom)
  }
}

node_domain_profile <- function(g) {
  ids <- V(g)$name
  domains <- factor(as.character(V(g)$domain))
  edges <- as_edgelist(g, names = FALSE)
  incidence <- function(end, neighbor) {
    table(factor(ids[edges[, end]], levels = ids), domains[edges[, neighbor]])
  }
  list(incoming = incidence(2, 1), outgoing = incidence(1, 2))
}

generate_validated_nodedom <- function(g, n) {
  sampler <- nodedom$nullB_one
  baseline <- node_domain_profile(g)
  # Use a local copy so the validation wrapper cannot affect other callers.
  generate <- nodedom$generate_domainmix_null
  sampler_env <- new.env(parent = nodedom)
  environment(generate) <- sampler_env
  sampler_env$nullB_one <- function(...) {
    draw <- sampler(...)
    if (!is_simple(draw$graph) || !identical(node_domain_profile(draw$graph), baseline)) {
      stop("NodeDom draw failed simplicity or ID-aligned node-domain profile checks.")
    }
    draw
  }
  generate(g, n, SWAPS_PER_EDGE, ALLOW_SELF_LOOPS, ALLOW_MULTI_EDGES, NULLB_RETRY_MAX)
}

generate_degree_null <- function(g, n = N_NULL) {
  niter <- max(1L, as.integer(NITER_DEGSEQ_FACTOR * ecount(g)))
  mat <- matrix(NA_real_, nrow = n, ncol = length(TRIAD_NAMES))
  colnames(mat) <- TRIAD_NAMES
  for (i in seq_len(n)) {
    gr <- rewire(g, with = keeping_degseq(niter = niter))
    gr <- simplify(gr, remove.multiple = TRUE, remove.loops = TRUE, edge.attr.comb = "first")
    mat[i, ] <- as.numeric(triad_census(gr))
  }
  mat
}

sig_stars <- function(q) {
  if (is.na(q)) return(NA_character_)
  if (q < 0.001) return("***")
  if (q < 0.01) return("**")
  if (q < 0.05) return("*")
  "ns"
}

summarize_null <- function(g, null_mat, scenario, null_type) {
  obs <- as.numeric(triad_census(g))
  names(obs) <- TRIAD_NAMES
  null_mean <- colMeans(null_mat, na.rm = TRUE)
  null_sd <- apply(null_mat, 2, sd, na.rm = TRUE)
  z <- (obs - null_mean) / null_sd
  p_emp <- sapply(seq_along(TRIAD_NAMES), function(j) {
    x <- null_mat[, j]
    mu <- mean(x, na.rm = TRUE)
    d <- abs(obs[j] - mu)
    (1 + sum(abs(x - mu) >= d, na.rm = TRUE)) / (sum(is.finite(x)) + 1)
  })
  q <- p.adjust(p_emp, method = "BH")
  tibble(
    scenario = scenario,
    null_type = null_type,
    triad = TRIAD_NAMES,
    observed = as.numeric(obs),
    null_mean = as.numeric(null_mean),
    null_sd = as.numeric(null_sd),
    z_score = as.numeric(z),
    p_empirical_2sided = as.numeric(p_emp),
    q_bh_fdr = as.numeric(q),
    sig_fdr = vapply(q, sig_stars, character(1)),
    oe = as.numeric(obs / null_mean),
    direction = case_when(z > 0 ~ "over_represented", z < 0 ~ "under_represented", TRUE ~ "neutral")
  )
}

message("Aggregate nodes excluded:")
print(aggregate_nodes)
message(sprintf("Full graph: %d nodes, %d edges", vcount(g_hips), ecount(g_hips)))
message(sprintf("No-aggregate graph: %d nodes, %d edges", vcount(g_noagg), ecount(g_noagg)))

if (file.exists(cache_deg)) {
  null_deg <- readRDS(cache_deg)
} else {
  message("Generating no-aggregate degree-preserving null matrix...")
  null_deg <- generate_degree_null(g_noagg, N_NULL)
  saveRDS(null_deg, cache_deg)
}

if (file.exists(cache_dom)) {
  null_dom <- readRDS(cache_dom)
} else {
  message("Generating no-aggregate degree+domain-mix null matrix...")
  # Use the same seed whether or not the Deg cache exists.
  set.seed(as.integer(CFG$seed))
  null_dom <- generate_validated_nodedom(g_noagg, N_NULL)
  saveRDS(null_dom, cache_dom)
}

overview <- bind_rows(
  component_summary(g_hips, "Full network"),
  component_summary(g_noagg, "Exclude 8 aggregate nodes")
)

centrality_full <- centrality_tbl(g_hips) %>% mutate(scenario = "Full network", .before = 1)
centrality_noagg <- centrality_tbl(g_noagg) %>% mutate(scenario = "Exclude 8 aggregate nodes", .before = 1)

quad_full <- quadrant_summary(g_hips, "Full network")
quad_noagg <- quadrant_summary(g_noagg, "Exclude 8 aggregate nodes")

triad_overview <- bind_rows(
  triad_summary(g_hips, "Full network"),
  triad_summary(g_noagg, "Exclude 8 aggregate nodes")
)

triad_counts <- bind_rows(
  triad_counts_tbl(g_hips, "Full network"),
  triad_counts_tbl(g_noagg, "Exclude 8 aggregate nodes")
) %>%
  group_by(triad) %>%
  mutate(full_count = count[scenario == "Full network"][1]) %>%
  ungroup() %>%
  mutate(delta_vs_full = count - full_count)

null_results <- bind_rows(
  summarize_null(g_noagg, null_deg, "Exclude 8 aggregate nodes", "Degree-preserving"),
  summarize_null(g_noagg, null_dom, "Exclude 8 aggregate nodes", "Degree + DomainMix")
)

top_centrality_noagg <- centrality_noagg %>%
  group_by(scenario) %>%
  arrange(desc(total_degree), .by_group = TRUE) %>%
  slice_head(n = 20) %>%
  ungroup()

wb <- createWorkbook()
addWorksheet(wb, "Excluded_nodes")
writeData(wb, "Excluded_nodes", aggregate_nodes)
addWorksheet(wb, "Overview_components")
writeData(wb, "Overview_components", overview)
addWorksheet(wb, "Centrality_no_aggregate")
writeData(wb, "Centrality_no_aggregate", centrality_noagg)
addWorksheet(wb, "Top20_centrality_noagg")
writeData(wb, "Top20_centrality_noagg", top_centrality_noagg)
addWorksheet(wb, "Quadrants_summary")
writeData(wb, "Quadrants_summary", bind_rows(quad_full$summary, quad_noagg$summary))
addWorksheet(wb, "Quadrants_chisq")
writeData(wb, "Quadrants_chisq", bind_rows(quad_full$chi, quad_noagg$chi))
addWorksheet(wb, "Triad_overview")
writeData(wb, "Triad_overview", triad_overview)
addWorksheet(wb, "Triad_counts")
writeData(wb, "Triad_counts", triad_counts)
addWorksheet(wb, "Null_noagg")
writeData(wb, "Null_noagg", null_results)
addWorksheet(wb, "Meta")
writeData(wb, "Meta", tibble(
  item = c(
    "SEED", "N_NULL", "excluded_rule", "degree_null_niter_factor",
    "domainmix_swaps_per_edge", "allow_self_loops", "allow_multi_edges",
    "domainmix_retry_max", "cache_degree", "cache_domainmix", "domainmix_validation"
  ),
  value = c(
    CFG$seed, N_NULL, "nodes$type == 'Several Hazards'",
    NITER_DEGSEQ_FACTOR, SWAPS_PER_EDGE, ALLOW_SELF_LOOPS, ALLOW_MULTI_EDGES,
    NULLB_RETRY_MAX, display_path(cache_deg), display_path(cache_dom),
    "R/31 sampler; simple graph and ID-aligned incoming/outgoing counts by domain for every draw"
  )
))
saveWorkbook(wb, out_xlsx, overwrite = TRUE)

plot_df <- triad_counts %>%
  filter(!triad %in% DISCONNECTED_TRIAD_NAMES) %>%
  mutate(triad = factor(triad, levels = CONNECTED_TRIAD_NAMES))

p <- ggplot(plot_df, aes(x = triad, y = count, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_y_continuous(labels = comma) +
  labs(
    title = "Connected triad counts: full network vs excluding aggregate nodes",
    x = "Triad type",
    y = "Count",
    fill = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(out_png, p, width = 10.5, height = 5.8, dpi = 300)

message("Wrote: ", out_xlsx)
message("Wrote: ", out_png)
