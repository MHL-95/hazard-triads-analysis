# ==============================================================================
# 31_triad_null_zscore.R
# Compare the observed triad census with 1,000-graph Deg and NodeDom ensembles.
# Level 1 is Deg (rewiring with fixed in-degree and out-degree). Level 2 is
# NodeDom (edge swaps that also fix each node's degrees by domain).
# Outputs: outputs/tables/triads_null_model.xlsx and two figures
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
  library(igraph)
  library(dplyr)
  library(tibble)
  library(openxlsx)
  library(ggplot2)
  library(scales)
  library(tidyr)
})

# ------------------------------------------------------------------------------
# 0) Parameters
# ------------------------------------------------------------------------------
SEED   <- as.integer(CFG$seed)
N_NULL <- as.integer(CFG$n_random)

# rewiring intensity for Level1
NITER_DEGSEQ_FACTOR <- 10

# Level2 swap intensity
SWAPS_PER_EDGE    <- 20
ALLOW_SELF_LOOPS  <- FALSE
ALLOW_MULTI_EDGES <- FALSE
NULLB_RETRY_MAX   <- 30

# cache policy
USE_CACHE   <- TRUE
FORCE_RERUN <- FALSE

set.seed(SEED)

# ------------------------------------------------------------------------------
# 1) Paths
# ------------------------------------------------------------------------------
out_tables <- CFG$out_tables
out_cache  <- CFG$out_cache
out_figs   <- CFG$out_figs

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_cache,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_figs,   recursive = TRUE, showWarnings = FALSE)

xlsx_path <- file.path(out_tables, "triads_null_model.xlsx")
png_z_path <- file.path(out_figs, "triads_null_zscore_bar.png")
png_dist_connected_path <- file.path(out_figs, "triad_distribution_connected_observed_vs_randommean_sig.png")

cache_rds_deg <- file.path(out_cache, sprintf("triads_null_matrix_degrewire_%d.rds", N_NULL))
cache_rds_dom <- file.path(out_cache, sprintf("triads_null_matrix_domainmix_%d.rds", N_NULL))

# ------------------------------------------------------------------------------
# 2) Triad names
# ------------------------------------------------------------------------------
triad_names <- TRIAD_NAMES

# ------------------------------------------------------------------------------
# 3) Utilities
# ------------------------------------------------------------------------------
ensure_numeric_matrix <- function(x, ncol_expected = 16, colnames_expected = triad_names) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x)) stop("Expected a matrix/data.frame for null matrix.")
  if (ncol(x) != ncol_expected) stop(sprintf("Null matrix must have %d columns, got %d.", ncol_expected, ncol(x)))
  suppressWarnings(storage.mode(x) <- "numeric")
  if (!is.numeric(x)) stop("Null matrix must be numeric after coercion.")
  colnames(x) <- colnames_expected
  x
}

stars_map <- function(x) ifelse(is.na(x) | x == "ns", "", x)

sig_stars <- function(q) {
  if (is.na(q)) return(NA_character_)
  if (q < 0.001) return("***")
  if (q < 0.01)  return("**")
  if (q < 0.05)  return("*")
  "ns"
}

# ------------------------------------------------------------------------------
# 4) Observed
# ------------------------------------------------------------------------------
g_obs <- g_hips
if (!igraph::is_directed(g_obs)) stop("g_hips must be directed.")

obs_vec <- as.numeric(igraph::triad_census(g_obs))
if (length(obs_vec) != 16) stop("triad_census(g_hips) is not length 16.")
names(obs_vec) <- triad_names


# ------------------------------------------------------------------------------
# 5) Level 1 null: Degree-preserving (rewire keeping_degseq)
# ------------------------------------------------------------------------------
generate_deg_null <- function(g, n, niter_factor = 10) {
  n <- as.integer(n)
  mat <- matrix(NA_real_, nrow = n, ncol = length(triad_names))
  colnames(mat) <- triad_names
  
  niter <- max(1L, as.integer(niter_factor * igraph::ecount(g)))
  
  for (i in seq_len(n)) {
    g_r <- igraph::rewire(g, with = igraph::keeping_degseq(niter = niter))
    g_r <- igraph::simplify(g_r, remove.multiple = TRUE, remove.loops = TRUE, edge.attr.comb = "first")
    mat[i, ] <- as.numeric(igraph::triad_census(g_r))
  }
  mat
}

# ------------------------------------------------------------------------------
# 6) Level 2 null: Degree + DomainMix constrained (bucket-preserving swaps)
# ------------------------------------------------------------------------------
edge_key <- function(u, v) paste0(u, "->", v)

build_edge_set <- function(edges_uv) {
  keys <- paste0(edges_uv$u, "->", edges_uv$v)
  list2env(as.list(setNames(rep(TRUE, length(keys)), keys)), parent = emptyenv())
}

edge_exists <- function(edge_set, u, v) exists(edge_key(u, v), envir = edge_set, inherits = FALSE)
edge_add    <- function(edge_set, u, v) assign(edge_key(u, v), TRUE, envir = edge_set)
edge_remove <- function(edge_set, u, v) rm(list = edge_key(u, v), envir = edge_set)

domain_bucket_id <- function(du, dv) paste0(du, "||", dv)

get_working_edges <- function(g) {
  el <- igraph::as_edgelist(g, names = TRUE)
  data.frame(u = el[, 1], v = el[, 2], stringsAsFactors = FALSE)
}

make_buckets <- function(edges_uv, dom_map) {
  du <- dom_map[edges_uv$u]
  dv <- dom_map[edges_uv$v]
  bucket <- mapply(domain_bucket_id, du, dv, USE.NAMES = FALSE)
  split(seq_len(nrow(edges_uv)), bucket)
}

nullB_one <- function(g, swaps_per_edge = 20,
                      allow_self_loops = FALSE, allow_multi_edges = FALSE) {
  
  if (is.null(igraph::V(g)$domain)) stop("Vertex attribute 'domain' is missing on g_hips. Check 01_shared.R.")
  dom_map <- setNames(as.character(igraph::V(g)$domain), igraph::V(g)$name)
  
  edges_uv <- get_working_edges(g)
  nE <- nrow(edges_uv)
  
  edge_set <- build_edge_set(edges_uv)
  
  buckets <- make_buckets(edges_uv, dom_map)
  bucket_names <- names(buckets)
  bucket_names <- bucket_names[sapply(buckets[bucket_names], length) >= 2]
  if (length(bucket_names) == 0) stop("No domain-pair bucket has >=2 edges (cannot swap).")
  
  n_attempt <- max(1L, as.integer(swaps_per_edge * nE))
  n_accept <- 0L
  
  for (t in seq_len(n_attempt)) {
    b <- sample(bucket_names, 1)
    idxs <- buckets[[b]]
    if (length(idxs) < 2) next
    
    pick <- sample(idxs, 2, replace = FALSE)
    i <- pick[1]; j <- pick[2]
    
    u <- edges_uv$u[i]; v <- edges_uv$v[i]
    x <- edges_uv$u[j]; y <- edges_uv$v[j]
    
    # propose: u->y, x->v  (keeps bucket)
    if (!allow_self_loops) {
      if (u == y || x == v) next
    }
    if (!allow_multi_edges) {
      if (edge_exists(edge_set, u, y)) next
      if (edge_exists(edge_set, x, v)) next
    }
    
    # accept
    edge_remove(edge_set, u, v)
    edge_remove(edge_set, x, y)
    edge_add(edge_set, u, y)
    edge_add(edge_set, x, v)
    
    edges_uv$v[i] <- y
    edges_uv$v[j] <- v
    n_accept <- n_accept + 1L
  }
  
  g_new <- igraph::graph_from_data_frame(
    edges_uv, directed = TRUE,
    vertices = data.frame(name = igraph::V(g)$name, stringsAsFactors = FALSE)
  )
  
  g_new <- igraph::simplify(
    g_new,
    remove.multiple = !allow_multi_edges,
    remove.loops = !allow_self_loops,
    edge.attr.comb = "first"
  )
  
  igraph::V(g_new)$domain <- dom_map[igraph::V(g_new)$name]
  
  list(graph = g_new, attempted = n_attempt, accepted = n_accept)
}

generate_domainmix_null <- function(g, n,
                                    swaps_per_edge = 20,
                                    allow_self_loops = FALSE,
                                    allow_multi_edges = FALSE,
                                    retry_max = 30) {
  
  n <- as.integer(n)
  mat <- matrix(NA_real_, nrow = n, ncol = length(triad_names))
  colnames(mat) <- triad_names
  
  deg_in_obs  <- igraph::degree(g, mode = "in")
  deg_out_obs <- igraph::degree(g, mode = "out")
  
  for (k in seq_len(n)) {
    retry <- 0L
    repeat {
      retry <- retry + 1L
      one <- nullB_one(g, swaps_per_edge, allow_self_loops, allow_multi_edges)
      
      deg_ok <- identical(igraph::degree(one$graph, mode = "in"),  deg_in_obs) &&
        identical(igraph::degree(one$graph, mode = "out"), deg_out_obs)
      
      if (!deg_ok && retry >= retry_max) {
        stop("Domain-mixing null failed ID-aligned degree invariants after ",
             retry_max, " attempts; no invalid replicate was recorded.")
      }
      if (deg_ok) {
        mat[k, ] <- as.numeric(igraph::triad_census(one$graph))
        break
      }
    }
  }
  mat
}

# ------------------------------------------------------------------------------
# 7) Summary (FULL version with FDR etc.)
# ------------------------------------------------------------------------------
summarize_triad <- function(obs_vec, null_mat) {
  
  null_mat <- ensure_numeric_matrix(null_mat, 16, triad_names)
  
  null_mean <- colMeans(null_mat, na.rm = TRUE)
  null_sd   <- apply(null_mat, 2, sd, na.rm = TRUE)
  
  z  <- (obs_vec - null_mean) / null_sd
  oe <- obs_vec / null_mean
  
  # Monte Carlo empirical two-sided p around null mean (same as your 31 logic)
  p_emp <- sapply(seq_along(triad_names), function(j) {
    x <- null_mat[, j]
    mu <- mean(x, na.rm = TRUE)
    d  <- abs(obs_vec[j] - mu)
    (1 + sum(abs(x - mu) >= d, na.rm = TRUE)) / (sum(is.finite(x)) + 1)
  })
  
  q_bh_fdr <- p.adjust(p_emp, method = "BH")
  
  null_q05 <- apply(null_mat, 2, quantile, 0.05, na.rm = TRUE)
  null_q50 <- apply(null_mat, 2, quantile, 0.50, na.rm = TRUE)
  null_q95 <- apply(null_mat, 2, quantile, 0.95, na.rm = TRUE)
  
  sig_fdr <- vapply(q_bh_fdr, sig_stars, character(1))
  
  direction <- dplyr::case_when(
    is.na(z) ~ NA_character_,
    z > 0 ~ "over_represented",
    z < 0 ~ "under_represented",
    TRUE  ~ "neutral"
  )
  
  tibble(
    triad = triad_names,
    observed = as.numeric(obs_vec),
    null_mean = as.numeric(null_mean),
    null_sd = as.numeric(null_sd),
    z_score = as.numeric(z),
    p_empirical_2sided = as.numeric(p_emp),
    q_bh_fdr = as.numeric(q_bh_fdr),
    sig_fdr = sig_fdr,
    null_q05 = as.numeric(null_q05),
    null_q50 = as.numeric(null_q50),
    null_q95 = as.numeric(null_q95),
    oe = as.numeric(oe),
    direction = direction
  )
}

# ------------------------------------------------------------------------------
# 8) Run models (with cache)
# ------------------------------------------------------------------------------
cat("Running triad_null:\n")
cat("  SEED =", SEED, "\n")
cat("  N_NULL =", N_NULL, "\n")

# Preserve the NodeDom stream used when the Deg cache is already available.
node_dom_rng <- get(".Random.seed", envir = globalenv())

# Level 1
if (USE_CACHE && file.exists(cache_rds_deg) && !FORCE_RERUN) {
  cat("Loading cached Level1 null:", display_path(cache_rds_deg), "\n")
  null_deg <- readRDS(cache_rds_deg)
} else {
  cat("Generating Level1 (Degree-preserving) null...\n")
  null_deg <- generate_deg_null(g_obs, N_NULL, niter_factor = NITER_DEGSEQ_FACTOR)
  if (USE_CACHE) saveRDS(null_deg, cache_rds_deg)
}
null_deg <- ensure_numeric_matrix(null_deg, 16, triad_names)

# Level 2
if (USE_CACHE && file.exists(cache_rds_dom) && !FORCE_RERUN) {
  cat("Loading cached Level2 null:", display_path(cache_rds_dom), "\n")
  null_dom <- readRDS(cache_rds_dom)
} else {
  cat("Generating Level2 (Degree + DomainMix) null...\n")
  assign(".Random.seed", node_dom_rng, envir = globalenv())
  null_dom <- generate_domainmix_null(
    g_obs, N_NULL,
    swaps_per_edge = SWAPS_PER_EDGE,
    allow_self_loops = ALLOW_SELF_LOOPS,
    allow_multi_edges = ALLOW_MULTI_EDGES,
    retry_max = NULLB_RETRY_MAX
  )
  if (USE_CACHE) saveRDS(null_dom, cache_rds_dom)
}
null_dom <- ensure_numeric_matrix(null_dom, 16, triad_names)

tbl_deg <- summarize_triad(obs_vec, null_deg) %>% mutate(null_type = "Degree-preserving")
tbl_dom <- summarize_triad(obs_vec, null_dom) %>% mutate(null_type = "Degree + DomainMix")

# ------------------------------------------------------------------------------
# 9) Figures (ONLY TWO; Level1 + Level2 in the SAME figure)
# ------------------------------------------------------------------------------
# --- Plot 1: Z-score bars (Degree vs DomainMix in ONE figure; stars on bar ends)
z_df <- bind_rows(
  tbl_deg %>% mutate(model = "Degree-preserving"),
  tbl_dom %>% mutate(model = "Degree + DomainMix")
) %>%
  mutate(
    triad = factor(triad, levels = triad_names),
    model = factor(model, levels = c("Degree-preserving", "Degree + DomainMix")),
    star_label = ifelse(sig_fdr == "ns" | is.na(sig_fdr), "", sig_fdr),
    hjust_val  = ifelse(z_score >= 0, -0.25, 1.25)
  )

p_z <- ggplot(z_df, aes(x = triad, y = z_score, fill = model)) +
  geom_col(width = 0.75, position = position_dodge(width = 0.8)) +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed", linewidth = 0.5, alpha = 0.7) +
  coord_flip() +
  theme_minimal(base_size = 13) +
  labs(
    title = "Triad significance (null model Z-scores)",
    subtitle = paste0(
      "Two null ensembles: Degree-preserving vs Degree+DomainMix; n = ", N_NULL,
      " samples each; BH-FDR: ***<0.001, **<0.01, *<0.05"
    ),
    x = NULL, y = "Z-score", fill = NULL
  ) +
  geom_text(
    aes(label = star_label, hjust = hjust_val),
    position = position_dodge(width = 0.8),
    size = 4,
    na.rm = TRUE
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12)))

if (exists("save_fig", mode = "function")) {
  save_fig(basename(png_z_path), p_z, width = 9.5, height = 6.2, dpi = 300)
} else {
  ggsave(png_z_path, p_z, width = 9.5, height = 6.2, dpi = 300)
}
cat("Exported PNG:\n  ", display_path(png_z_path), "\n")

# --- Plot 2: Connected triad distribution (Observed vs TWO null means in ONE figure)
connected_exclude <- c("003", "012", "102")

null_mean_deg <- colMeans(null_deg, na.rm = TRUE)
null_mean_dom <- colMeans(null_dom, na.rm = TRUE)

dist_df <- tibble(
  triad = triad_names,
  observed = as.numeric(obs_vec),
  null_mean_degree = as.numeric(null_mean_deg),
  null_mean_domainmix = as.numeric(null_mean_dom)
) %>%
  filter(!triad %in% connected_exclude) %>%
  arrange(desc(observed))

# factor order so largest observed appears at top
dist_levels_desc <- dist_df$triad
dist_df <- dist_df %>% mutate(triad = factor(triad, levels = rev(dist_levels_desc)))

dist_long <- dist_df %>%
  pivot_longer(
    cols = c(observed, null_mean_degree, null_mean_domainmix),
    names_to = "series",
    values_to = "count"
  ) %>%
  mutate(
    series = case_match(series,
                        "observed"              ~ "Observed",
                        "null_mean_degree"      ~ "Random mean (Degree)",
                        "null_mean_domainmix"   ~ "Random mean (DomainMix)"),
    series = factor(series, levels = c("Observed", "Random mean (Degree)", "Random mean (DomainMix)"))
  )

x_max <- max(dist_long$count, na.rm = TRUE)
star_offset <- 0.02 * x_max

# --- stars on each null-mean bar end (NOT **/** label) ---
stars_deg <- dist_df %>%
  left_join(tbl_deg %>% select(triad, sig_fdr) %>% rename(sig_deg = sig_fdr), by = "triad") %>%
  mutate(
    star  = stars_map(sig_deg),
    series = "Random mean (Degree)",
    x_pos = null_mean_degree + star_offset
  ) %>%
  filter(star != "")

stars_dom <- dist_df %>%
  left_join(tbl_dom %>% select(triad, sig_fdr) %>% rename(sig_dom = sig_fdr), by = "triad") %>%
  mutate(
    star  = stars_map(sig_dom),
    series = "Random mean (DomainMix)",
    x_pos = null_mean_domainmix + star_offset
  ) %>%
  filter(star != "")

stars_all <- bind_rows(stars_deg, stars_dom) %>%
  mutate(series = factor(series, levels = c("Observed", "Random mean (Degree)", "Random mean (DomainMix)")))

p_dist <- ggplot(dist_long, aes(x = count, y = triad, fill = series)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.75) +
  geom_text(
    data = stars_all,
    aes(x = x_pos, y = triad, label = star, group = series),
    inherit.aes = FALSE,
    position = position_dodge(width = 0.85),
    hjust = 0,
    size = 4.8,
    fontface = "bold"
  ) +
  scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0.00, 0.14))) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 22),
    plot.subtitle = element_text(size = 14),
    axis.title.x = element_text(size = 18),
    axis.title.y = element_text(size = 18),
    axis.text = element_text(size = 13)
  ) +
  labs(
    title = "Connected Triad Motif Distribution",
    subtitle = "Observed counts vs null means (Degree-preserving & Degree+DomainMix); stars denote BH-FDR significance for each null mean",
    x = "Absolute count",
    y = "Triad type",
    fill = NULL
  )

if (exists("save_fig", mode = "function")) {
  save_fig(basename(png_dist_connected_path), p_dist, width = 12.8, height = 8.2, dpi = 300)
} else {
  ggsave(png_dist_connected_path, p_dist, width = 12.8, height = 8.2, dpi = 300)
}
cat("Exported PNG:\n  ", display_path(png_dist_connected_path), "\n")

# ------------------------------------------------------------------------------
# 10) Export Excel
# ------------------------------------------------------------------------------
wb <- createWorkbook()

addWorksheet(wb, "Level1_Degree")
addWorksheet(wb, "Level2_DomainMix")
addWorksheet(wb, "NullMatrix_Degree")
addWorksheet(wb, "NullMatrix_DomainMix")
addWorksheet(wb, "Meta")

writeData(wb, "Level1_Degree", tbl_deg)
writeData(wb, "Level2_DomainMix", tbl_dom)

writeData(wb, "NullMatrix_Degree", as.data.frame(null_deg))
writeData(wb, "NullMatrix_DomainMix", as.data.frame(null_dom))

meta <- tibble(
  item = c(
    "SEED","N_NULL",
    "Level1_method","Level1_niter_factor",
    "Level2_method","SWAPS_PER_EDGE","ALLOW_SELF_LOOPS","ALLOW_MULTI_EDGES","NULLB_RETRY_MAX",
    "cache_deg","cache_dom"
  ),
  value = c(
    SEED, N_NULL,
    "rewire keeping_degseq + simplify (simple graph)", NITER_DEGSEQ_FACTOR,
    "bucket-preserving swaps within (domain_src, domain_dst)", SWAPS_PER_EDGE, ALLOW_SELF_LOOPS, ALLOW_MULTI_EDGES, NULLB_RETRY_MAX,
    display_path(cache_rds_deg), display_path(cache_rds_dom)
  )
)
writeData(wb, "Meta", meta)

saveWorkbook(wb, xlsx_path, overwrite = TRUE)

cat("\ntriad_null complete\n")
cat("  XLSX :", display_path(xlsx_path), "\n")
cat("  FIG1 :", display_path(png_z_path), "\n")
cat("  FIG2 :", display_path(png_dist_connected_path), "\n")
cat("  Cache:", display_path(cache_rds_deg), "\n")
cat("         ", display_path(cache_rds_dom), "\n")
