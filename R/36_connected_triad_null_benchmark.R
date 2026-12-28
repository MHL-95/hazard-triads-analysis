# ==============================================================================
# 36_connected_triad_null_benchmark.R
# Compare connected-triad totals with the 1,000-graph Deg and NodeDom ensembles,
# for the 244-node and 236-node networks. Also report mutual dyads and the
# W - 2T decomposition. Reads cached censuses only.
# Outputs: outputs/tables/connected_triad_benchmark.xlsx
#          outputs/figures/connected_triad_benchmark.png
# Depends on: 00_config.R, 01_shared.R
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
  library(tibble)
  library(tidyr)
  library(igraph)
  library(openxlsx)
  library(ggplot2)
})

N_NULL <- as.integer(CFG$n_random)

# Number of mutual dyads contained in one triad of each class, in TRIAD_NAMES
# order. Each mutual dyad of the whole graph occurs in exactly (n - 2) triads,
# so summing these weights over a census recovers the graph's mutual-dyad count
# without needing the graph realisation itself.
MUTUAL_PER_TRIAD <- c(
  "003" = 0, "012" = 0, "102" = 1,
  "021D" = 0, "021U" = 0, "021C" = 0,
  "111D" = 1, "111U" = 1,
  "030T" = 0, "030C" = 0,
  "201" = 2,
  "120D" = 1, "120U" = 1, "120C" = 1,
  "210" = 2, "300" = 3
)
stopifnot(identical(names(MUTUAL_PER_TRIAD), TRIAD_NAMES))

disc_idx <- match(DISCONNECTED_TRIAD_NAMES, TRIAD_NAMES)

# ------------------------------------------------------------------------------
# Graph populations: full graph, and the hazard-only graph used for sensitivity
# ------------------------------------------------------------------------------
aggregate_ids <- nodes %>%
  dplyr::filter(grepl("Several Hazards", .data$label_en, fixed = TRUE)) %>%
  dplyr::pull(id) %>%
  as.character()
stopifnot(length(aggregate_ids) == 8L)

g_no_agg <- igraph::delete_vertices(g_hips, aggregate_ids)

populations <- list(
  full = list(
    graph = g_hips,
    label = "Full graph (244 nodes, includes 8 domain aggregates)",
    caches = c(
      "Degree-preserving"      = "triads_null_matrix_degrewire_1000.rds",
      "Degree + domain-mixing" = "triads_null_matrix_domainmix_1000.rds"
    )
  ),
  no_aggregate = list(
    graph = g_no_agg,
    label = "Hazard-only graph (236 nodes, aggregates excluded)",
    caches = c(
      "Degree-preserving"      = "triads_null_matrix_no_aggregate_degrewire_1000.rds",
      "Degree + domain-mixing" = "triads_null_matrix_no_aggregate_domainmix_validated_1000.rds"
    )
  )
)

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------

# Two-sided empirical Monte Carlo p-value with a plus-one correction, using
# absolute distance from the ensemble mean. Matches Supplementary Method S4.
empirical_p <- function(null_vec, observed) {
  mu <- mean(null_vec)
  (1 + sum(abs(null_vec - mu) >= abs(observed - mu))) / (length(null_vec) + 1)
}

# Connected induced triples equal W - 2T on the underlying undirected graph,
# where W counts two-edge wedges and T counts triangles. The identity makes the
# deficit decomposable into a wedge-opportunity term and a closure term.
wedge_triangle <- function(g) {
  gu <- igraph::as_undirected(g, mode = "collapse")
  deg <- igraph::degree(gu)
  tibble::tibble(
    wedges    = sum(choose(as.numeric(deg), 2)),
    triangles = sum(igraph::count_triangles(gu)) / 3
  )
}

read_null <- function(filename) {
  path <- file.path(CFG$out_cache, filename)
  if (!file.exists(path)) {
    stop("Missing null cache: ", display_path(path),
         "\nRun R/31_triad_null_zscore.R (or R/35 for the no-aggregate caches) first.")
  }
  m <- readRDS(path)
  if (!is.matrix(m) || ncol(m) != length(TRIAD_NAMES)) {
    stop("Unexpected cache shape in ", display_path(path))
  }
  if (!identical(colnames(m), TRIAD_NAMES)) {
    stop("Unexpected cache column names in ", display_path(path))
  }
  m
}

# ------------------------------------------------------------------------------
# Benchmark
# ------------------------------------------------------------------------------
benchmark_rows <- list()
recip_rows <- list()
decomp_rows <- list()
draw_rows <- list()

for (pop_name in names(populations)) {
  pop <- populations[[pop_name]]
  g <- pop$graph
  n_v <- igraph::vcount(g)
  n_e <- igraph::ecount(g)
  possible <- choose(n_v, 3)

  census_obs <- as.numeric(igraph::triad_census(g))
  names(census_obs) <- TRIAD_NAMES
  obs_connected <- sum(census_obs[-disc_idx])

  # Every census row must account for the same number of triples.
  stopifnot(abs(sum(census_obs) - possible) < 0.5)

  wt_obs <- wedge_triangle(g)
  obs_mutual <- igraph::dyad_census(g)$mut

  for (null_label in names(pop$caches)) {
    m <- read_null(pop$caches[[null_label]])
    stopifnot(nrow(m) == N_NULL, all(abs(rowSums(m) - possible) < 0.5))

    null_connected <- rowSums(m[, -disc_idx, drop = FALSE])
    mu <- mean(null_connected)
    sd_null <- sd(null_connected)

    benchmark_rows[[length(benchmark_rows) + 1L]] <- tibble::tibble(
      population       = pop$label,
      null_model       = null_label,
      nodes            = n_v,
      edges            = n_e,
      possible_triples = possible,
      observed         = obs_connected,
      observed_pct     = 100 * obs_connected / possible,
      null_mean        = mu,
      null_sd          = sd_null,
      null_min         = min(null_connected),
      null_max         = max(null_connected),
      null_mean_pct    = 100 * mu / possible,
      oe_ratio         = obs_connected / mu,
      deficit_pct      = 100 * (mu - obs_connected) / mu,
      z                = (obs_connected - mu) / sd_null,
      p_empirical      = empirical_p(null_connected, obs_connected)
    )

    # Reciprocity diagnostic: recovered from the census rows.
    null_mutual <- as.vector(m %*% MUTUAL_PER_TRIAD) / (n_v - 2)
    recip_rows[[length(recip_rows) + 1L]] <- tibble::tibble(
      population            = pop$label,
      null_model            = null_label,
      observed_mutual_dyads = obs_mutual,
      observed_reciprocity  = igraph::reciprocity(g),
      null_mutual_mean      = mean(null_mutual),
      null_mutual_sd        = sd(null_mutual),
      null_mutual_min       = min(null_mutual),
      null_mutual_max       = max(null_mutual),
      null_recip_mean       = 2 * mean(null_mutual) / n_e,
      null_recip_max        = 2 * max(null_mutual) / n_e,
      observed_above_all_replicates = obs_mutual > max(null_mutual),
      cor_030T_mutual       = cor(m[, "030T"], null_mutual),
      cor_connected_mutual  = cor(null_connected, null_mutual)
    )

    if (identical(pop_name, "full")) {
      draw_rows[[length(draw_rows) + 1L]] <- tibble::tibble(
        null_model      = null_label,
        replicate       = seq_len(nrow(m)),
        connected_total = null_connected
      )
    }
  }

  decomp_rows[[length(decomp_rows) + 1L]] <- tibble::tibble(
    population         = pop$label,
    observed_connected = obs_connected,
    observed_wedges    = wt_obs$wedges,
    observed_triangles = wt_obs$triangles,
    identity_check     = wt_obs$wedges - 2 * wt_obs$triangles
  )
}

benchmark <- dplyr::bind_rows(benchmark_rows)
recip_diag <- dplyr::bind_rows(recip_rows)
decomposition <- dplyr::bind_rows(decomp_rows)
null_draws <- dplyr::bind_rows(draw_rows)

# The W - 2T identity must reproduce the census-based connected total exactly.
stopifnot(all(abs(decomposition$identity_check - decomposition$observed_connected) < 0.5))

# ------------------------------------------------------------------------------
# Figure: observed value against each null distribution (full graph)
# ------------------------------------------------------------------------------
obs_full <- benchmark %>%
  dplyr::filter(population == populations$full$label) %>%
  dplyr::select(null_model, observed, null_mean, oe_ratio, z) %>%
  dplyr::distinct()

p_bench <- ggplot(null_draws, aes(x = connected_total)) +
  geom_histogram(bins = 45, fill = "#b8c9d6", colour = "white", linewidth = 0.2) +
  geom_vline(
    data = obs_full, aes(xintercept = null_mean),
    linetype = "dashed", colour = "#4a4a4a", linewidth = 0.4
  ) +
  geom_vline(
    data = obs_full, aes(xintercept = observed),
    colour = "#e1585d", linewidth = 0.7
  ) +
  geom_text(
    data = obs_full,
    aes(x = observed, y = Inf,
        label = sprintf("observed 40,729\nO/E = %.3f, z = %.1f", oe_ratio, z)),
    hjust = -0.06, vjust = 1.4, size = 3.1, colour = "#e1585d", lineheight = 1.05
  ) +
  facet_wrap(~ null_model, ncol = 1, scales = "free_x") +
  scale_x_continuous(labels = scales::comma) +
  labs(
    title = "The realised connected-triad total falls below both null expectations",
    subtitle = paste(
      "Connected triads (13 classes) in", format(N_NULL, big.mark = ","),
      "randomised directed networks per ensemble.",
      "\nDashed line: ensemble mean. Neither ensemble preserves reciprocity."
    ),
    x = "Connected triads per randomised network",
    y = "Replicates"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", hjust = 0),
    plot.title = element_text(face = "bold")
  )

save_fig("connected_triad_benchmark.png", p_bench, width = 8.2, height = 6.0, dpi = 600)

# ------------------------------------------------------------------------------
# Workbook
# ------------------------------------------------------------------------------
readme <- tibble::tribble(
  ~item, ~value,
  "script", "R/36_connected_triad_null_benchmark.R",
  "null replicates per ensemble", format(N_NULL, big.mark = ","),
  "null source", "cached censuses from R/31 and R/35, including the validated hazard-only NodeDom run",
  "seed of cached ensembles", as.character(CFG$seed),
  "connected triads", "13 classes; 003, 012 and 102 are not connected and are excluded",
  "empirical p", "two-sided, absolute distance from ensemble mean, plus-one corrected",
  "note", "These ensembles do not fix reciprocity. See Table S4 for all five 10,000-graph ensembles."
)

wb <- createWorkbook()
for (nm in c("readme", "benchmark", "reciprocity_diagnostic", "wedge_triangle_decomposition")) {
  addWorksheet(wb, nm)
}
writeData(wb, "readme", readme)
writeData(wb, "benchmark", benchmark)
writeData(wb, "reciprocity_diagnostic", recip_diag)
writeData(wb, "wedge_triangle_decomposition", decomposition)
for (nm in c("benchmark", "reciprocity_diagnostic", "wedge_triangle_decomposition")) {
  freezePane(wb, nm, firstRow = TRUE)
}
out_xlsx <- file.path(CFG$out_tables, "connected_triad_benchmark.xlsx")
saveWorkbook(wb, out_xlsx, overwrite = TRUE)

# ------------------------------------------------------------------------------
# Console summary
# ------------------------------------------------------------------------------
cat("\n--- Connected-triad benchmark ---\n")
benchmark %>%
  dplyr::mutate(dplyr::across(c(oe_ratio, z, deficit_pct), ~ round(.x, 3))) %>%
  dplyr::select(population, null_model, observed, null_mean, oe_ratio, deficit_pct, z, p_empirical) %>%
  as.data.frame() %>%
  print(row.names = FALSE)

cat("\n--- Reciprocity diagnostic ---\n")
recip_diag %>%
  dplyr::select(population, null_model, observed_mutual_dyads, null_mutual_mean,
                null_mutual_max, observed_above_all_replicates, cor_030T_mutual) %>%
  dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 3))) %>%
  as.data.frame() %>%
  print(row.names = FALSE)

cat("\nWrote:\n")
cat(" -", display_path(out_xlsx), "\n")
cat(" -", display_path(file.path(CFG$out_figs, "connected_triad_benchmark.png")), "\n")
