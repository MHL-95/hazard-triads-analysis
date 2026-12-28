# ==============================================================================
# 42_manuscript_figures.R
# Draw main-text Figures 3-5 and export every plotted value.
#   Figure 3: Figure_3_null_ensembles and Figure_3_source_data.xlsx
#   Figure 4: Figure_4_domain_roles_scc and Figure_4_source_data.xlsx
#   Figure 5: Figure_5_flood_windows and Figure_5_source_data.xlsx
# Reads the workbooks from R/31c, R/31e, R/37, R/38 and R/38b.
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
  library(dplyr); library(tidyr); library(tibble); library(ggplot2)
  library(patchwork); library(openxlsx)
})

# ==============================================================================
# Figure 3: five null ensembles
# ==============================================================================
local({
# ------------------------------------------------------------------------------
# 1. Inputs (fail with the name of the producing script if a cache is missing)
# ------------------------------------------------------------------------------
n3_xlsx <- require_input(
  file.path(CFG$out_tables, "domain_mixing_10000.xlsx"),
  "R/31d_global_domainmix_null.R and R/31e_n3_report.R"
)
ab_xlsx <- require_input(
  file.path(CFG$out_tables, "deg_nodedom_10000.xlsx"),
  "R/31c_null_AB_resolution_match.R"
)

code_to_label <- NULL_ENSEMBLE_LABELS   # A = Deg, N3 = Deg+Mix, C = Deg+Rec, D = Deg+Mix+Rec, B = NodeDom
model_levels <- unname(code_to_label)
primary_models <- model_levels[1:4]

group_of <- function(model) {
  factor(ifelse(model %in% primary_models, "2 x 2 design", "Sensitivity"),
         levels = c("2 x 2 design", "Sensitivity"))
}

class_summary <- openxlsx::read.xlsx(n3_xlsx, sheet = "ABN3CD_summary") %>%
  dplyr::mutate(model = factor(code_to_label[model], levels = model_levels))

connected_primary <- openxlsx::read.xlsx(n3_xlsx, sheet = "Connected") %>%
  dplyr::transmute(model = code_to_label[model], observed, null_mean, null_sd)

connected_nodedom <- openxlsx::read.xlsx(ab_xlsx, sheet = "connected_10000") %>%
  dplyr::filter(ensemble == "B_10000") %>%
  dplyr::transmute(model = "NodeDom", observed, null_mean, null_sd)

connected <- dplyr::bind_rows(connected_primary, connected_nodedom) %>%
  dplyr::mutate(
    model = factor(model, levels = model_levels),
    group = group_of(model),
    lo = null_mean - 1.96 * null_sd,
    hi = null_mean + 1.96 * null_sd,
    deficit_pct = 100 * (null_mean - observed) / null_mean
  )

# ------------------------------------------------------------------------------
# 2. Consistency checks against the observed network and the manuscript numbers
# ------------------------------------------------------------------------------
obs_census <- setNames(as.numeric(igraph::triad_census(g_hips)), TRIAD_NAMES)
obs_connected <- sum(obs_census[CONNECTED_TRIAD_NAMES])

stopifnot(
  setequal(as.character(unique(class_summary$model)), model_levels),
  all(table(class_summary$model) == 16L),
  nrow(connected) == 5L,
  all(connected$observed == obs_connected),
  obs_connected == 40729
)
obs_check <- class_summary %>%
  dplyr::mutate(expected = obs_census[statistic]) %>%
  dplyr::filter(observed != expected)
if (nrow(obs_check) > 0) stop("Observed counts in ABN3CD_summary differ from the triad census.")

# ------------------------------------------------------------------------------
# 3. Panel (a): expected connected triads
# ------------------------------------------------------------------------------
col_primary  <- comparison_colors[["All"]]   # "#456990"
col_nodedom  <- "grey55"
col_observed <- "#e1585d"                    # observed-value colour in R/36

obs_label <- data.frame(
  group = factor("2 x 2 design", levels = levels(connected$group)),
  x = obs_connected, label = "observed 40,729"
)

p_a <- ggplot(connected, aes(y = model, x = null_mean)) +
  geom_vline(xintercept = obs_connected, colour = col_observed,
             linetype = "dashed", linewidth = 0.6) +
  geom_errorbar(aes(xmin = lo, xmax = hi, colour = group),
                width = 0.28, linewidth = 0.6, orientation = "y") +
  geom_point(aes(colour = group), size = 2.6) +
  geom_text(aes(x = hi, label = sprintf("%.1f%% below", deficit_pct)),
            hjust = -0.12, size = 2.7, colour = "grey30") +
  geom_text(data = obs_label, aes(x = x, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.06, vjust = 1.6, size = 2.9, colour = col_observed) +
  scale_colour_manual(values = c("2 x 2 design" = col_primary, "Sensitivity" = col_nodedom),
                      guide = "none") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(labels = scales::comma, limits = c(40500, 46200),
                     breaks = seq(41000, 45000, 1000)) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  labs(title = "(a) Connected triads",
       x = "Connected triads (null mean ± 1.96 SD)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    strip.text.y = element_blank(),
    panel.spacing.y = unit(10, "pt"),
    plot.title = element_text(face = "bold")
  )

# ------------------------------------------------------------------------------
# 4. Panel (b): O/E heatmap, 13 connected classes x 5 ensembles
# ------------------------------------------------------------------------------
class_groups <- tibble::tribble(
  ~statistic, ~structure,
  "021D", "open",
  "021U", "open",
  "021C", "open",
  "111D", "open with\nmutual dyad",
  "111U", "open with\nmutual dyad",
  "201",  "open with\nmutual dyad",
  "030T", "closed: feed-forward\nand reciprocal",
  "120D", "closed: feed-forward\nand reciprocal",
  "120U", "closed: feed-forward\nand reciprocal",
  "210",  "closed: feed-forward\nand reciprocal",
  "300",  "closed: feed-forward\nand reciprocal",
  "030C", "cyclic",
  "120C", "cyclic"
)

heat <- class_summary %>%
  dplyr::filter(statistic %in% CONNECTED_TRIAD_NAMES) %>%
  dplyr::inner_join(class_groups, by = "statistic") %>%
  dplyr::mutate(
    statistic = factor(statistic, levels = rev(class_groups$statistic)),
    structure = factor(structure, levels = unique(class_groups$structure)),
    group = group_of(model),
    log2_oe = pmax(pmin(log2(oe), 2), -2),
    significant = q_bh_connected13 < 0.05,
    label = sprintf("%.2f%s", oe, ifelse(significant, "*", "")),
    text_col = ifelse(abs(log2_oe) > 1.1, "white", "grey10")
  )
stopifnot(nrow(heat) == 13L * 5L, !anyNA(heat$q_bh_connected13))

p_b <- ggplot(heat, aes(x = model, y = statistic, fill = log2_oe)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = label, colour = text_col), size = 2.6) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = "#3B5BA5", mid = "white", high = "#B40426", midpoint = 0,
    limits = c(-2, 2), breaks = c(-2, -1, 0, 1, 2),
    labels = c("0.25", "0.5", "1", "2", "≥4"),
    name = "O/E\n(log scale)"
  ) +
  facet_grid(structure ~ group, scales = "free", space = "free", switch = "y") +
  labs(title = "(b) Observed/expected by class", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, hjust = 1, size = 7.5, colour = "grey35"),
    strip.text.x = element_text(size = 8, colour = "grey35"),
    panel.spacing.x = unit(8, "pt"),
    panel.spacing.y = unit(3, "pt"),
    legend.title = element_text(size = 8),
    plot.title = element_text(face = "bold")
  )

fig2 <- p_a + p_b + patchwork::plot_layout(widths = c(1, 1.35)) +
  patchwork::plot_annotation(
    caption = "Stars: Benjamini–Hochberg q < 0.05 across the 13 connected classes. 10,000 graphs per ensemble."
  )

save_fig("Figure_3_null_ensembles.png", fig2, width = 10, height = 5.4, dpi = 600)
ggsave(file.path(CFG$out_figs, "Figure_3_null_ensembles.pdf"), fig2,
       width = 10, height = 5.4, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 5. Source data for every plotted value
# ------------------------------------------------------------------------------
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "readme")
openxlsx::writeData(wb, "readme", tibble::tribble(
  ~item, ~value,
  "script", "R/42_manuscript_figures.R",
  "figure", "Manuscript Figure 3",
  "panel a", "null mean and SD of connected triads per ensemble; interval = mean +/- 1.96 SD",
  "panel b", "O/E per connected class; star = BH13 q < 0.05; colour = log2(O/E) clipped at +/-2",
  "ensemble codes", "A = Deg, N3 = Deg+Mix, C = Deg+Rec, D = Deg+Mix+Rec, B = NodeDom",
  "replicates", "10,000 graphs per ensemble; Deg+Mix, Deg+Rec and Deg+Mix+Rec are MCMC draws",
  "inputs", paste(display_path(n3_xlsx), display_path(ab_xlsx), sep = "; ")
))
openxlsx::addWorksheet(wb, "panel_a_connected")
openxlsx::writeData(wb, "panel_a_connected", connected %>% dplyr::select(-group))
openxlsx::addWorksheet(wb, "panel_b_oe")
openxlsx::writeData(wb, "panel_b_oe", heat %>%
  dplyr::arrange(model, match(as.character(statistic), class_groups$statistic)) %>%
  dplyr::select(model, statistic, structure, observed, null_mean, null_sd, oe, z,
                p_empirical, q_bh_connected13, q_bh, significant))
openxlsx::saveWorkbook(wb, file.path(CFG$out_tables, "Figure_3_source_data.xlsx"), overwrite = TRUE)

cat("Figure 3 written:", display_path(file.path(CFG$out_figs, "Figure_3_null_ensembles.png")), "\n")
})

# ==============================================================================
# Figure 4: 021C domain tuples and largest SCC
# ==============================================================================
local({
joint_xlsx <- require_input(file.path(CFG$out_tables, "021c_joint_domains.xlsx"),
                            "R/38_021c_joint_domain_roles.R")
five_xlsx <- require_input(file.path(CFG$out_tables, "021c_joint_five_models.xlsx"),
                           "R/38b_021c_joint_five_models.R")
scc_xlsx <- require_input(file.path(CFG$out_tables, "scc_feedback_structure.xlsx"),
                          "R/37_scc_feedback_structure.R")

bar_outline <- "grey30"

# ------------------------------------------------------------------------------
# 1. Panel (a): realised 021C domain combinations against the five null
#    ensembles. Same visual grammar as Figure 3 panel (a): the four ensembles
#    of the 2 x 2 design share one facet, NodeDom is a separate sensitivity
#    facet, and the observed value is a dashed reference line. A short tick at
#    288 marks the number of combinations that are feasible once the domain-
#    mixing matrix is fixed (Deg+Mix, Deg+Mix+Rec, NodeDom only); it is not
#    drawn for Deg or Deg+Rec, which do not constrain domain mixing.
# ------------------------------------------------------------------------------
joint <- openxlsx::read.xlsx(joint_xlsx, sheet = "joint_realised")
n_chains <- sum(joint$n)
obs_census <- setNames(as.numeric(igraph::triad_census(g_hips)), TRIAD_NAMES)
stopifnot(n_chains == obs_census[["021C"]], n_chains == 8940, nrow(joint) == 196)

code_to_label <- NULL_ENSEMBLE_LABELS   # A = Deg, N3 = Deg+Mix, C = Deg+Rec, D = Deg+Mix+Rec, B = NodeDom
model_levels <- unname(code_to_label)
primary_models <- model_levels[1:4]
mixing_fixed_models <- c("Deg+Mix", "Deg+Mix+Rec", "NodeDom")

group_of <- function(model) {
  factor(ifelse(model %in% primary_models, "2 x 2 design", "Sensitivity"),
         levels = c("2 x 2 design", "Sensitivity"))
}

support <- openxlsx::read.xlsx(five_xlsx, sheet = "Five_model_support") %>%
  dplyr::filter(statistic == "realised_domain_support") %>%
  dplyr::transmute(model = code_to_label[model], observed, null_mean, null_sd, z) %>%
  dplyr::mutate(
    model = factor(model, levels = model_levels),
    group = group_of(model),
    lo = null_mean - 1.96 * null_sd,
    hi = null_mean + 1.96 * null_sd
  ) %>%
  dplyr::arrange(model)
stopifnot(nrow(support) == 5L, all(support$observed == 196), setequal(support$model, model_levels))

col_primary  <- comparison_colors[["All"]]
col_nodedom  <- "grey55"
col_observed <- "#e1585d"

obs_support_label <- data.frame(
  group = factor("2 x 2 design", levels = levels(support$group)),
  x = 196, label = "observed 196"
)
mixing_ref <- support %>% dplyr::filter(model %in% mixing_fixed_models)
mixing_note <- data.frame(
  group = factor("Sensitivity", levels = levels(support$group)),
  model = factor("NodeDom", levels = model_levels),
  x = 288, label = "288 feasible\nunder fixed mixing"
)

p_a <- ggplot(support, aes(y = model, x = null_mean)) +
  geom_vline(xintercept = 196, colour = col_observed, linetype = "dashed", linewidth = 0.6) +
  geom_errorbar(aes(xmin = lo, xmax = hi, colour = group), width = 0.28, linewidth = 0.6) +
  geom_point(aes(colour = group), size = 2.6) +
  # The mixing-feasibility tick uses a 3-row subset (Deg+Mix, Deg+Mix+Rec,
  # NodeDom only). It must be layered after the full 5-row data above: with
  # facet_grid(scales = "free_y", space = "free_y"), whichever layer trains
  # the y scale first sets each panel's category order, and a layer with a
  # partial factor trains it incorrectly if it goes first.
  geom_point(data = mixing_ref, aes(x = 288), shape = 124, size = 5, colour = "grey55") +
  geom_text(aes(x = pmax(hi, 288), label = sprintf("z = %.1f", z)),
            hjust = -0.12, size = 2.7, colour = "grey30") +
  geom_text(data = obs_support_label, aes(x = x, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 1.05, vjust = 1.6, size = 2.9, colour = col_observed) +
  geom_text(data = mixing_note, aes(x = x, y = model, label = label), inherit.aes = FALSE,
            position = position_nudge(y = 0.34),
            hjust = -0.08, vjust = 0, size = 2.3, colour = "grey45", lineheight = 0.85) +
  scale_colour_manual(values = c("2 x 2 design" = col_primary, "Sensitivity" = col_nodedom),
                      guide = "none") +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(limits = c(150, 400), breaks = seq(150, 350, 50)) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  labs(title = "(a) Realised 021C domain combinations",
       subtitle = "Observed vs five null ensembles (mean ± 1.96 SD); observed 196 of 288 feasible",
       x = "Realised source–relay–sink domain combinations", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    strip.text.y = element_blank(),
    panel.spacing.y = unit(10, "pt"),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 8, colour = "grey30")
  )

# ------------------------------------------------------------------------------
# 2. Panel (b): domain composition of the largest SCC
# ------------------------------------------------------------------------------
core_summary <- openxlsx::read.xlsx(scc_xlsx, sheet = "core_summary")
core_nodes <- as.numeric(core_summary$value[core_summary$property == "Nodes in largest SCC"])
core_edges <- as.numeric(core_summary$value[core_summary$property == "Induced directed edges"])

composition <- openxlsx::read.xlsx(scc_xlsx, sheet = "domain_composition") %>%
  dplyr::mutate(domain = factor(domain, levels = domain)) %>%
  dplyr::arrange(dplyr::desc(in_core))
composition$domain <- factor(composition$domain, levels = composition$domain)

scc <- igraph::components(g_hips, mode = "strong")
stopifnot(
  sum(composition$in_core) == core_nodes, core_nodes == max(scc$csize),
  core_nodes == 141, core_edges == 1269,
  sum(composition$total) == igraph::vcount(g_hips)
)
mh_row <- composition %>% dplyr::filter(domain == "MH")

p_b <- ggplot(composition, aes(x = domain, y = in_core, fill = domain)) +
  geom_col(width = 0.68, colour = bar_outline, linewidth = 0.25) +
  geom_text(aes(label = in_core), vjust = -0.5, size = 3) +
  annotate("text", x = which(levels(composition$domain) == "MH"), y = mh_row$in_core + 10,
           label = sprintf("%d of %d\nMH hazards", mh_row$in_core, mh_row$total),
           size = 2.8, lineheight = 0.9, colour = "grey25", vjust = 0) +
  scale_fill_manual(values = domain_colors, guide = "none") +
  scale_y_continuous(limits = c(0, 46), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "(b) Largest strongly connected component",
       subtitle = sprintf("%d of %d hazards; %s links. Descriptive: no null benchmark",
                          core_nodes, igraph::vcount(g_hips),
                          format(core_edges, big.mark = ",", trim = TRUE)),
       x = NULL, y = "Hazards in largest SCC") +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 8, colour = "grey30")
  )

fig3 <- p_a + p_b + patchwork::plot_layout(widths = c(1, 1.05))

save_fig("Figure_4_domain_roles_scc.png", fig3, width = 10, height = 4.2, dpi = 600)
ggsave(file.path(CFG$out_figs, "Figure_4_domain_roles_scc.pdf"), fig3,
       width = 10, height = 4.2, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 3. Source data
# ------------------------------------------------------------------------------
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "readme")
openxlsx::writeData(wb, "readme", tibble::tribble(
  ~item, ~value,
  "script", "R/42_manuscript_figures.R",
  "figure", "Manuscript Figure 4",
  "panel a", "realised 021C source-relay-sink domain combinations (observed 196) vs five null ensembles (mean +/- 1.96 SD); tick at 288 = combinations feasible once domain mixing is fixed (Deg+Mix, Deg+Mix+Rec, NodeDom only)",
  "panel b", "nodes of the largest strongly connected component by domain",
  "note", "The 021C total is also below expectation, so fewer chains explain part of the gap in panel a (Method S6). Panel b has no null benchmark.",
  "ensemble codes", "A = Deg, N3 = Deg+Mix, C = Deg+Rec, D = Deg+Mix+Rec, B = NodeDom",
  "inputs", paste(display_path(joint_xlsx), display_path(five_xlsx), display_path(scc_xlsx), sep = "; ")
))
openxlsx::addWorksheet(wb, "panel_a_support_nulls")
openxlsx::writeData(wb, "panel_a_support_nulls", support %>%
  dplyr::select(model, observed, null_mean, null_sd, lo, hi, z))
openxlsx::addWorksheet(wb, "panel_b_scc_domains")
openxlsx::writeData(wb, "panel_b_scc_domains", composition)
openxlsx::saveWorkbook(wb, file.path(CFG$out_tables, "Figure_4_source_data.xlsx"), overwrite = TRUE)

cat("Figure 4 written:", display_path(file.path(CFG$out_figs, "Figure_4_domain_roles_scc.png")), "\n")
})

# ==============================================================================
# Figure 5: flood-pathway triad windows
# ==============================================================================
local({
vname   <- igraph::V(g_hips)$name
vlabel  <- igraph::V(g_hips)$label_en
vdomain <- as.character(igraph::V(g_hips)$domain)
A <- as.matrix(igraph::as_adjacency_matrix(g_hips))

# ------------------------------------------------------------------------------
# 1. Hazards (ids as in R/41) and window definitions
# ------------------------------------------------------------------------------
nodes6 <- tibble::tribble(
  ~handle,      ~id,      ~expected_label,                   ~short,                             ~x,  ~y,  ~lab_above,
  "rain",       "MH0402", "Rain",                            "Rain",                             0.0, 0.5, FALSE,
  "fluvial",    "MH0604", "Fluvial (Riverine) Flooding",     "Fluvial (riverine)\nflooding",     1.0, 0.5, FALSE,
  "crit_infra", "TL0207", "Critical Infrastructure Failure", "Critical infrastructure\nfailure", 2.0, 1.0, TRUE,
  "power",      "TL0209", "Power Outage / Blackout",         "Power outage /\nblackout",         3.0, 0.5, FALSE,
  "supply",     "TL0206", "Supply Chain Failure",            "Supply chain\nfailure",            2.0, 0.0, FALSE,
  "financial",  "SO0401", "Financial Shock",                 "Financial\nshock",                 3.9, 0.0, FALSE
)
idx <- match(nodes6$id, vname)
if (anyNA(idx)) stop("Node id not found in g_hips: ", paste(nodes6$id[is.na(idx)], collapse = ", "))
if (!identical(vlabel[idx], nodes6$expected_label)) {
  stop("Node labels in g_hips differ from those expected for Figure 5.")
}
nodes6$domain <- factor(vdomain[idx], levels = domain_levels)
id_of <- setNames(nodes6$id, nodes6$handle)
short_of <- setNames(nodes6$short, nodes6$handle)

windows <- tibble::tribble(
  ~window, ~apex,        ~left,        ~right,      ~stated_class,
  1L,      "fluvial",    "rain",       "crit_infra", "021C",
  2L,      "crit_infra", "fluvial",    "power",      "111D",
  3L,      "power",      "crit_infra", "supply",     "120C",
  4L,      "supply",     "power",      "financial",  "021C"
)

triad_class <- function(ids) {
  cen <- as.numeric(igraph::triad_census(igraph::induced_subgraph(g_hips, ids)))
  TRIAD_NAMES[which(cen > 0)]
}
windows$computed_class <- vapply(seq_len(nrow(windows)), function(i) {
  triad_class(id_of[c(windows$apex[i], windows$left[i], windows$right[i])])
}, character(1))
if (!identical(windows$computed_class, windows$stated_class)) {
  stop("A window's computed triad class differs from the class stated in the manuscript.")
}

# ------------------------------------------------------------------------------
# 2. Edge geometry: every documented link among a set of nodes; a mutual dyad is
#    drawn as two offset arrows (same convention as R/41 panel b).
# ------------------------------------------------------------------------------
edge_segments <- function(handles, x, y, r, off) {
  rows <- list()
  for (a in seq_along(handles)) for (b in seq_along(handles)) {
    if (a == b) next
    ia <- id_of[[handles[a]]]; ib <- id_of[[handles[b]]]
    if (A[ia, ib] != 1) next
    mutual <- A[ib, ia] == 1
    dx <- x[b] - x[a]; dy <- y[b] - y[a]; L <- sqrt(dx^2 + dy^2)
    shift <- if (mutual) off else 0
    px <- -dy / L * shift; py <- dx / L * shift
    rows[[length(rows) + 1L]] <- tibble::tibble(
      from = handles[a], to = handles[b], mutual = mutual,
      x0 = x[a] + px + dx / L * r, y0 = y[a] + py + dy / L * r,
      x1 = x[b] + px - dx / L * r, y1 = y[b] + py - dy / L * r
    )
  }
  dplyr::bind_rows(rows)
}

edge_cols <- c(`FALSE` = "grey55", `TRUE` = "#e1585d")
edge_wids <- c(`FALSE` = 0.5, `TRUE` = 0.75)

# ------------------------------------------------------------------------------
# 3. Panel (a): the six hazards and all documented links among them
# ------------------------------------------------------------------------------
edges6 <- edge_segments(nodes6$handle, nodes6$x, nodes6$y, r = 0.17, off = 0.05)
stopifnot(nrow(edges6) == 8L)   # 7 dyads, one of them (crit_infra <-> power) mutual

p_a <- ggplot() +
  geom_segment(data = edges6,
               aes(x = x0, y = y0, xend = x1, yend = y1, colour = mutual, linewidth = mutual),
               arrow = arrow(length = unit(2.2, "mm"), type = "closed"), lineend = "round") +
  geom_point(data = nodes6, aes(x = x, y = y, fill = domain),
             shape = 21, size = 9, colour = "grey30", stroke = 0.4) +
  geom_text(data = nodes6,
            aes(x = x, y = y + ifelse(lab_above, 0.2, -0.2), label = short,
                vjust = ifelse(lab_above, 0, 1)),
            size = 2.9, lineheight = 0.9, colour = "grey15") +
  scale_colour_manual(values = edge_cols,
                      labels = c(`FALSE` = "Asymmetric link", `TRUE` = "Reciprocal link (mutual dyad)"),
                      name = NULL) +
  scale_linewidth_manual(values = edge_wids, guide = "none") +
  scale_fill_manual(values = domain_colors, drop = TRUE, name = "Domain") +
  coord_cartesian(xlim = c(-0.35, 4.35), ylim = c(-0.45, 1.45), clip = "off") +
  guides(colour = guide_legend(order = 1, override.aes = list(linewidth = 1)),
         fill = guide_legend(order = 2, override.aes = list(size = 5))) +
  labs(title = "(a) Documented links among the six hazards on the illustrative route") +
  theme_void(base_size = 10) +
  theme(legend.position = "top", legend.box = "horizontal",
        legend.text = element_text(size = 8),
        plot.title = element_text(face = "bold", margin = margin(b = 4)))

# ------------------------------------------------------------------------------
# 4. Panels (b)-(e): one triangle per window
# ------------------------------------------------------------------------------
tri_x <- c(0.5, 0.06, 0.94); tri_y <- c(0.92, 0.16, 0.16)
node_rows <- list(); edge_rows <- list()
panel_titles <- sprintf("(%s) Triad %d: %s", letters[2:5], windows$window, windows$computed_class)
for (i in seq_len(nrow(windows))) {
  h <- c(windows$apex[i], windows$left[i], windows$right[i])
  node_rows[[i]] <- tibble::tibble(
    panel = panel_titles[i], handle = h, x = tri_x, y = tri_y,
    domain = nodes6$domain[match(h, nodes6$handle)], short = short_of[h],
    lab_y = tri_y + c(0.12, -0.12, -0.12), lab_vjust = c(0, 1, 1)
  )
  edge_rows[[i]] <- edge_segments(h, tri_x, tri_y, r = 0.13, off = 0.04) %>%
    dplyr::mutate(panel = panel_titles[i])
}
win_nodes <- dplyr::bind_rows(node_rows) %>% dplyr::mutate(panel = factor(panel, panel_titles))
win_edges <- dplyr::bind_rows(edge_rows) %>% dplyr::mutate(panel = factor(panel, panel_titles))

p_w <- ggplot() +
  geom_segment(data = win_edges,
               aes(x = x0, y = y0, xend = x1, yend = y1, colour = mutual, linewidth = mutual),
               arrow = arrow(length = unit(1.8, "mm"), type = "closed"), lineend = "round") +
  geom_point(data = win_nodes, aes(x = x, y = y, fill = domain),
             shape = 21, size = 6.5, colour = "grey30", stroke = 0.35) +
  geom_text(data = win_nodes, aes(x = x, y = lab_y, label = short, vjust = lab_vjust),
            size = 2.3, lineheight = 0.9, colour = "grey20") +
  scale_colour_manual(values = edge_cols, guide = "none") +
  scale_linewidth_manual(values = edge_wids, guide = "none") +
  scale_fill_manual(values = domain_colors, guide = "none") +
  facet_wrap(~ panel, nrow = 1) +
  coord_cartesian(xlim = c(-0.2, 1.2), ylim = c(-0.3, 1.25), clip = "off") +
  theme_void(base_size = 10) +
  theme(strip.text = element_text(face = "bold", size = 9.5, hjust = 0.5, margin = margin(b = 6)),
        panel.spacing = unit(10, "pt"))

fig4 <- p_a / p_w + patchwork::plot_layout(heights = c(1.35, 1))

save_fig("Figure_5_flood_windows.png", fig4, width = 9, height = 6.2, dpi = 600)
ggsave(file.path(CFG$out_figs, "Figure_5_flood_windows.pdf"), fig4,
       width = 9, height = 6.2, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 5. Source data
# ------------------------------------------------------------------------------
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "readme")
openxlsx::writeData(wb, "readme", tibble::tribble(
  ~item, ~value,
  "script", "R/42_manuscript_figures.R",
  "figure", "Manuscript Figure 5",
  "edges", "read from g_hips (data/raw/edges_0920.xlsx); no link is inferred from the event narrative",
  "window class", "igraph::triad_census() on each induced three-node subgraph; checked against the manuscript",
  "full subgraph", "10 nodes, 21 links: R/41_worked_example_2021_floods.R, SI Table S10",
  "note", "Illustration only; no null model is applied"
))
openxlsx::addWorksheet(wb, "nodes")
openxlsx::writeData(wb, "nodes", nodes6 %>%
  dplyr::transmute(handle, id, label = expected_label, domain = as.character(domain)))
openxlsx::addWorksheet(wb, "panel_a_links")
openxlsx::writeData(wb, "panel_a_links", edges6 %>%
  dplyr::transmute(from_id = id_of[from], to_id = id_of[to], mutual))
openxlsx::addWorksheet(wb, "windows")
openxlsx::writeData(wb, "windows", windows %>%
  dplyr::mutate(apex_id = id_of[apex], left_id = id_of[left], right_id = id_of[right]))
openxlsx::saveWorkbook(wb, file.path(CFG$out_tables, "Figure_5_source_data.xlsx"), overwrite = TRUE)

cat("Figure 5 written:", display_path(file.path(CFG$out_figs, "Figure_5_flood_windows.png")), "\n")
})
