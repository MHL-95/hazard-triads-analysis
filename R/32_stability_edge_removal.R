# ==============================================================================
# 32_stability_edge_removal.R
# Randomly remove 10%, 20% and 30% of links, 500 times each, and record the share
# of connected triads in the open 021 family (021D, 021U and 021C).
# Outputs: stability_edge_removal.xlsx and stability_edge_removal.png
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
  library(igraph)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(openxlsx)
  library(scales)
})

# ------------------------------------------------------------------------------
# 0) Parameters
# ------------------------------------------------------------------------------
SEED        <- as.integer(CFG$seed)   # 20250920, same as rest of pipeline
N_ITER      <- 500L                   # repetitions per removal level
P_REMOVE    <- c(0.10, 0.20, 0.30)   # edge removal proportions

CASCADE_MOTIFS   <- c("021D", "021U", "021C")
CONNECTED_EXCL   <- DISCONNECTED_TRIAD_NAMES   # disconnected triads to exclude

set.seed(SEED)

# ------------------------------------------------------------------------------
# 1) Observed baseline from the full graph (g_hips loaded via 01_shared.R)
# ------------------------------------------------------------------------------
obs_census   <- triad_census(g_hips)
obs_vec      <- setNames(as.numeric(obs_census), TRIAD_NAMES)
obs_connected <- obs_vec[!names(obs_vec) %in% CONNECTED_EXCL]
obs_cascade   <- sum(obs_vec[CASCADE_MOTIFS])
obs_total_con <- sum(obs_connected)
obs_prop      <- obs_cascade / obs_total_con
connected_triads_mh <- summarize_connected_triads_with_mh(g_hips)

E_total <- ecount(g_hips)

cat(sprintf("Full network: %d nodes, %d edges\n", vcount(g_hips), E_total))
cat(sprintf("Observed cascade proportion (021D+U+C / connected): %.4f (%.2f%%)\n",
            obs_prop, obs_prop * 100))
cat(sprintf("Observed connected triads with >=1 MH node: %d (%.2f%% of connected triads)\n",
            connected_triads_mh$summary$connected_triads_with_mh_count,
            connected_triads_mh$summary$connected_triads_with_mh_pct_of_connected * 100))

# ------------------------------------------------------------------------------
# 2) Stability simulation
# ------------------------------------------------------------------------------
run_stability <- function(g, p_remove, n_iter, seed_offset = 0L) {
  E_remove <- round(ecount(g) * p_remove)
  results  <- numeric(n_iter)
  
  for (i in seq_len(n_iter)) {
    set.seed(SEED + seed_offset + i)
    keep_idx   <- sample(ecount(g), ecount(g) - E_remove)
    g_sub      <- subgraph.edges(g, keep_idx, delete.vertices = FALSE)
    census     <- triad_census(g_sub)
    v          <- setNames(as.numeric(census), TRIAD_NAMES)
    v_con      <- v[!names(v) %in% CONNECTED_EXCL]
    total_con  <- sum(v_con)
    cascade_n  <- sum(v[CASCADE_MOTIFS])
    results[i] <- if (total_con > 0) cascade_n / total_con else NA_real_
  }
  results
}

cat("\nRunning stability simulations (500 iterations × 3 removal levels)...\n")

sim_results <- lapply(seq_along(P_REMOVE), function(j) {
  p   <- P_REMOVE[j]
  cat(sprintf("  p = %.0f%% removal...\n", p * 100))
  res <- run_stability(g_hips, p, N_ITER, seed_offset = j * 10000L)
  tibble(
    p_remove    = p,
    label       = sprintf("%.0f%% removed", p * 100),
    iteration   = seq_len(N_ITER),
    prop_cascade = res
  )
})

sim_df <- bind_rows(sim_results)

# ------------------------------------------------------------------------------
# 3) Summary statistics
# ------------------------------------------------------------------------------
summary_df <- sim_df %>%
  group_by(p_remove, label) %>%
  summarise(
    n          = sum(!is.na(prop_cascade)),
    mean       = mean(prop_cascade, na.rm = TRUE),
    sd         = sd(prop_cascade, na.rm = TRUE),
    ci_lo      = quantile(prop_cascade, 0.025, na.rm = TRUE),
    ci_hi      = quantile(prop_cascade, 0.975, na.rm = TRUE),
    min        = min(prop_cascade, na.rm = TRUE),
    max        = max(prop_cascade, na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  mutate(
    observed    = obs_prop,
    deviation   = mean - obs_prop,
    pct_change  = (mean - obs_prop) / obs_prop * 100
  )

# Bind observed row for display
display_df <- bind_rows(
  tibble(label = "Observed (0% removed)", p_remove = 0,
         mean = obs_prop, ci_lo = obs_prop, ci_hi = obs_prop,
         sd = 0, n = 1L, min = obs_prop, max = obs_prop,
         observed = obs_prop, deviation = 0, pct_change = 0),
  summary_df
) %>%
  arrange(p_remove)

cat("\n--- Stability Summary ---\n")
print(display_df %>% select(label, mean, ci_lo, ci_hi, pct_change) %>%
        mutate(across(where(is.numeric), ~round(., 4))))

# ------------------------------------------------------------------------------
# 4) Figure
# ------------------------------------------------------------------------------
plot_df <- sim_df %>%
  mutate(label = factor(label, levels = sprintf("%.0f%% removed", P_REMOVE * 100)))

# Point-and-CI summary for overlay
sum_plot <- summary_df %>%
  mutate(label = factor(label, levels = sprintf("%.0f%% removed", P_REMOVE * 100)))

neutral_col  <- "#4682B4"
observed_col <- "#E06C5A"

p_violin <- ggplot(plot_df, aes(x = label, y = prop_cascade)) +
  # Observed reference band
  annotate("rect",
           xmin = -Inf, xmax = Inf,
           ymin = obs_prop - 0.005, ymax = obs_prop + 0.005,
           fill = observed_col, alpha = 0.12) +
  geom_hline(yintercept = obs_prop, colour = observed_col,
             linewidth = 0.8, linetype = "dashed") +
  geom_violin(fill = neutral_col, alpha = 0.35, colour = "grey50", linewidth = 0.4) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white",
               colour = "grey30", linewidth = 0.5) +
  geom_point(data = sum_plot,
             aes(x = label, y = mean),
             colour = neutral_col, size = 2.8, shape = 21,
             fill = "white", stroke = 1.2) +
  geom_errorbar(data = sum_plot,
                aes(x = label, y = mean, ymin = ci_lo, ymax = ci_hi),
                width = 0.08, colour = neutral_col, linewidth = 0.7) +
  annotate("text", x = 3.45, y = obs_prop + 0.007,
           label = sprintf("Observed: %.3f", obs_prop),
           colour = observed_col, size = 3.5, hjust = 1) +
  scale_y_continuous(
    labels = percent_format(accuracy = 0.1),
    limits = c(NA, NA),
    expand = expansion(mult = c(0.04, 0.06))
  ) +
  labs(
    title    = "Stability of hierarchical cascade grammar under edge removal",
    subtitle = sprintf(
      "Proportion of connected triads in cascade families (021D + 021U + 021C); %d iterations per level",
      N_ITER),
    x = "Edge removal level",
    y = "Cascade proportion (021D + 021U + 021C)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11, colour = "grey40"),
    axis.title    = element_text(size = 12),
    panel.grid.minor = element_blank()
  )

# Bar chart of mean ± 95% CI across all levels including observed
bar_df <- display_df %>%
  mutate(label2 = factor(label,
                         levels = c("Observed (0% removed)", sprintf("%.0f%% removed", P_REMOVE * 100))))

p_bar <- ggplot(bar_df, aes(x = label2, y = mean,
                            ymin = ci_lo, ymax = ci_hi,
                            fill = label2 == "Observed (0% removed)")) +
  geom_col(width = 0.55, alpha = 0.85) +
  geom_errorbar(width = 0.15, linewidth = 0.7, colour = "grey30") +
  geom_text(aes(label = sprintf("%.3f", mean), y = mean + 0.004),
            size = 3.5, vjust = 0) +
  scale_fill_manual(values = c("TRUE" = observed_col, "FALSE" = neutral_col),
                    guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 0.1),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Mean cascade proportion",
       title = "Mean ± 95% CI by removal level") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

fig <- p_violin / p_bar +
  plot_layout(heights = c(2.5, 1)) +
  plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme(plot.tag = element_text(size = 14, face = "bold"))

save_fig("stability_edge_removal.png", fig, width = 9, height = 9, dpi = 300)
cat("Figure exported: stability_edge_removal.png\n")

# ------------------------------------------------------------------------------
# 5) Export table
# ------------------------------------------------------------------------------
out_path <- file.path(CFG$out_tables, "stability_edge_removal.xlsx")

wb <- createWorkbook()

# Sheet 1: Summary
addWorksheet(wb, "Summary")
writeData(wb, "Summary", display_df %>%
            mutate(across(where(is.numeric), ~round(., 5))))

addWorksheet(wb, "ConnectedTriads_MH")
writeData(wb, "ConnectedTriads_MH", connected_triads_mh$summary %>%
            mutate(across(where(is.numeric), ~round(., 6))))


# Sheet 2: All iterations (for reproducibility)
addWorksheet(wb, "All_iterations")
writeData(wb, "All_iterations", sim_df %>%
            mutate(prop_cascade = round(prop_cascade, 6)))

saveWorkbook(wb, out_path, overwrite = TRUE)
cat(sprintf("Table exported: %s\n", display_path(out_path)))

# ------------------------------------------------------------------------------
# 6) Console summary for copy-paste into SI
# ------------------------------------------------------------------------------
cat("\n=== SI-ready text ===\n")
for (i in seq_len(nrow(summary_df))) {
  r <- summary_df[i, ]
  cat(sprintf(
    "At %.0f%% edge removal (n = %d iterations): mean cascade proportion = %.3f (95%% CI: %.3f–%.3f), deviation from observed = %+.3f percentage points.\n",
    r$p_remove * 100, r$n, r$mean, r$ci_lo, r$ci_hi, r$deviation * 100
  ))
}
cat(sprintf("\nObserved (full network) cascade proportion: %.3f (%.2f%%)\n",
            obs_prop, obs_prop * 100))
cat(sprintf("Observed connected triads with >=1 MH node: %d (%.2f%% of connected triads)\n",
            connected_triads_mh$summary$connected_triads_with_mh_count,
            connected_triads_mh$summary$connected_triads_with_mh_pct_of_connected * 100))
