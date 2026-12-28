# ==============================================================================
# 37_scc_feedback_structure.R
# Describe strongly connected components, directed cycles and reachability.
# 030C counts induced cyclic triads. Simple directed 3-cycles, which may carry
# extra arcs, are counted separately.
# Outputs: outputs/tables/scc_feedback_structure.xlsx
#          outputs/figures/scc_structure.png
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

g <- g_hips
n_v <- igraph::vcount(g)
n_e <- igraph::ecount(g)
vname <- igraph::V(g)$name
vlabel <- igraph::V(g)$label_en
vdomain <- as.character(igraph::V(g)$domain)

# ------------------------------------------------------------------------------
# 1. Component census
# ------------------------------------------------------------------------------
sc <- igraph::components(g, mode = "strong")
wc <- igraph::components(g, mode = "weak")

core_id <- which.max(sc$csize)
core_idx <- which(sc$membership == core_id)
g_core <- igraph::induced_subgraph(g, core_idx)

nontrivial <- which(sc$csize > 1L)

component_census <- tibble::tibble(
  component = seq_along(sc$csize),
  size = as.integer(sc$csize)
) %>%
  dplyr::count(size, name = "n_components") %>%
  dplyr::arrange(dplyr::desc(size))

component_members <- purrr::map_dfr(nontrivial, function(k) {
  idx <- which(sc$membership == k)
  tibble::tibble(
    component = k,
    size = length(idx),
    id = vname[idx],
    label_en = vlabel[idx],
    domain = vdomain[idx]
  )
})

# ------------------------------------------------------------------------------
# 2. Largest SCC summary
# ------------------------------------------------------------------------------
core_summary <- tibble::tribble(
  ~property, ~value,
  "Nodes in largest SCC", as.character(igraph::vcount(g_core)),
  "Share of all nodes", sprintf("%.1f%%", 100 * igraph::vcount(g_core) / n_v),
  "Induced directed edges", as.character(igraph::ecount(g_core)),
  "Share of all edges", sprintf("%.1f%%", 100 * igraph::ecount(g_core) / n_e),
  "Density", sprintf("%.4f", igraph::edge_density(g_core)),
  "Density, whole graph", sprintf("%.4f", igraph::edge_density(g)),
  "Reciprocity (edge-based)", sprintf("%.4f", igraph::reciprocity(g_core)),
  "Reciprocity, whole graph (edge-based)", sprintf("%.4f", igraph::reciprocity(g)),
  "Reciprocity (mode = ratio)", sprintf("%.4f", igraph::reciprocity(g_core, mode = "ratio")),
  "Mutual dyads in core", as.character(igraph::dyad_census(g_core)$mut),
  "Strongly connected components", as.character(sc$no),
  "Non-trivial components (size > 1)", as.character(length(nontrivial)),
  "Singleton components", as.character(sum(sc$csize == 1L)),
  "Weakly connected components", as.character(wc$no),
  "SCC condensation is a DAG", as.character(igraph::is_dag(igraph::simplify(igraph::contract(g, sc$membership))))
)

domain_composition <- tibble::tibble(
  domain = vdomain,
  in_core = seq_len(n_v) %in% core_idx
) %>%
  dplyr::count(domain, in_core) %>%
  tidyr::pivot_wider(names_from = in_core, values_from = n, values_fill = 0L) %>%
  dplyr::rename(outside_core = `FALSE`, in_core = `TRUE`) %>%
  dplyr::mutate(
    total = outside_core + in_core,
    pct_of_domain_in_core = 100 * in_core / total,
    pct_of_core = 100 * in_core / length(core_idx)
  ) %>%
  dplyr::arrange(dplyr::desc(in_core))

# ------------------------------------------------------------------------------
# 3. Cycle structure
# ------------------------------------------------------------------------------
# A directed graph with no self-loops has no closed walk of length 3 that
# revisits a node, so trace(A^3) counts each simple 3-cycle three times.
count_3cycles <- function(gr) {
  A <- as.matrix(igraph::as_adjacency_matrix(gr))
  sum(diag(A %*% A %*% A)) / 3
}

# Simple directed 4-cycles with four distinct nodes. Each cycle is found from
# each of its four starting nodes, so the count is divided by four.
count_4cycles <- function(gr) {
  A <- as.matrix(igraph::as_adjacency_matrix(gr))
  diag(A) <- 0
  cnt <- 0
  for (i in seq_len(nrow(A))) {
    for (j in which(A[i, ] == 1)) {
      ks <- setdiff(which(A[j, ] == 1), i)
      for (k in ks) {
        ls <- which(A[k, ] == 1 & A[, i] == 1)
        cnt <- cnt + length(setdiff(ls, c(i, j)))
      }
    }
  }
  cnt / 4
}

cycle_counts <- tibble::tribble(
  ~scope, ~measure, ~value,
  "Whole graph", "Induced 030C class (triad census)", as.numeric(igraph::triad_census(g)[10]),
  "Whole graph", "Simple directed 2-cycles (mutual dyads)", as.numeric(igraph::dyad_census(g)$mut),
  "Whole graph", "Simple directed 3-cycles", count_3cycles(g),
  "Whole graph", "Simple directed 4-cycles", count_4cycles(g),
  "Largest SCC", "Simple directed 2-cycles (mutual dyads)", as.numeric(igraph::dyad_census(g_core)$mut),
  "Largest SCC", "Simple directed 3-cycles", count_3cycles(g_core),
  "Largest SCC", "Simple directed 4-cycles", count_4cycles(g_core)
)

# Consistency check: the census identity for simple 3-cycles.
cen <- as.numeric(igraph::triad_census(g))
names(cen) <- TRIAD_NAMES
stopifnot(abs(count_3cycles(g) - (cen["030C"] + cen["120C"] + cen["210"] + 2 * cen["300"])) < 0.5)

# Shortest cycle containing each edge / node inside the core.
core_names <- igraph::V(g_core)$name
D <- igraph::distances(g_core, mode = "out")
el_core <- igraph::as_edgelist(g_core)
edge_cycle_len <- 1 + D[cbind(match(el_core[, 2], core_names), match(el_core[, 1], core_names))]

edge_cycle_dist <- tibble::tibble(shortest_containing_cycle = as.integer(edge_cycle_len)) %>%
  dplyr::count(shortest_containing_cycle, name = "core_edges")

node_cycle_len <- vapply(seq_along(core_names), function(i) {
  outs <- which(igraph::as_adjacency_matrix(g_core)[i, ] == 1)
  if (!length(outs)) return(NA_integer_)
  as.integer(min(1 + D[outs, i]))
}, integer(1))

node_cycle_dist <- tibble::tibble(shortest_containing_cycle = node_cycle_len) %>%
  dplyr::count(shortest_containing_cycle, name = "core_nodes")

cycle_length_distribution <- dplyr::full_join(
  node_cycle_dist, edge_cycle_dist, by = "shortest_containing_cycle"
) %>%
  dplyr::arrange(shortest_containing_cycle) %>%
  tidyr::replace_na(list(core_nodes = 0L, core_edges = 0L))

# ------------------------------------------------------------------------------
# 4. Robustness of the core
# ------------------------------------------------------------------------------
core_n <- igraph::vcount(g_core)

node_removal <- vapply(seq_len(core_n), function(i) {
  sub <- igraph::delete_vertices(g_core, i)
  max(igraph::components(sub, mode = "strong")$csize)
}, numeric(1))

edge_is_bridge <- vapply(seq_len(igraph::ecount(g_core)), function(e) {
  sub <- igraph::delete_edges(g_core, e)
  igraph::components(sub, mode = "strong")$no > 1L
}, logical(1))

g_core_no_mutual <- local({
  A <- as.matrix(igraph::as_adjacency_matrix(g_core))
  mutual <- A * t(A)
  keep <- which(mutual[cbind(
    match(el_core[, 1], core_names), match(el_core[, 2], core_names)
  )] == 0)
  igraph::subgraph_from_edges(g_core, keep, delete.vertices = FALSE)
})
scc_no_mutual <- max(igraph::components(g_core_no_mutual, mode = "strong")$csize)

robustness <- tibble::tribble(
  ~measure, ~value,
  "Largest SCC after deleting any single core node, minimum", as.character(min(node_removal)),
  "Largest SCC after deleting any single core node, maximum", as.character(max(node_removal)),
  "Deletions leaving all remaining core nodes strongly connected",
    as.character(sum(node_removal == core_n - 1L)),
  "Core edges that are strong bridges", as.character(sum(edge_is_bridge)),
  "Core edges total", as.character(igraph::ecount(g_core)),
  "Core edges needing a containing cycle of length >= 4",
    as.character(sum(edge_cycle_len >= 4)),
  "Largest SCC of the core after removing every reciprocated arc",
    as.character(scc_no_mutual)
)

# ------------------------------------------------------------------------------
# 5. Directed position of MH hazards relative to the core
# ------------------------------------------------------------------------------
mh_idx <- which(vdomain == "MH")
mh_outside <- setdiff(mh_idx, core_idx)
core_rep <- core_idx[1]

reach_to_core <- igraph::distances(g, v = mh_outside, to = core_rep, mode = "out")
reach_from_core <- igraph::distances(g, v = core_rep, to = mh_outside, mode = "out")

mh_position <- tibble::tribble(
  ~measure, ~value,
  "MH nodes in the network", as.character(length(mh_idx)),
  "MH nodes inside the largest SCC", as.character(length(intersect(mh_idx, core_idx))),
  "MH nodes outside the largest SCC", as.character(length(mh_outside)),
  "Outside MH nodes that can reach the core", as.character(sum(is.finite(reach_to_core))),
  "Outside MH nodes reachable from the core", as.character(sum(is.finite(reach_from_core)))
)

# ------------------------------------------------------------------------------
# 6. Figure
# ------------------------------------------------------------------------------
p_domain <- domain_composition %>%
  dplyr::select(domain, in_core, outside_core) %>%
  tidyr::pivot_longer(c(in_core, outside_core), names_to = "position", values_to = "n") %>%
  dplyr::mutate(
    position = factor(position, levels = c("outside_core", "in_core"),
                      labels = c("Outside core", "In largest SCC")),
    domain = factor(domain, levels = rev(domain_composition$domain))
  ) %>%
  ggplot(aes(x = n, y = domain, fill = position)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c("Outside core" = "#dfe5ea", "In largest SCC" = "#43978F")) +
  labs(
    title = "a  Domain composition of the feedback core",
    subtitle = "141 of 244 nodes lie in one strongly connected component",
    x = "Hazard nodes", y = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold"))

p_cycle <- cycle_length_distribution %>%
  dplyr::filter(!is.na(shortest_containing_cycle)) %>%
  ggplot(aes(x = factor(shortest_containing_cycle), y = core_edges)) +
  geom_col(width = 0.72, fill = "#649cc9") +
  labs(
    title = "b  Shortest cycle containing each core edge",
    subtitle = sprintf("%d of %d core edges need a cycle of length 4 or more",
                       sum(edge_cycle_len >= 4), igraph::ecount(g_core)),
    x = "Length of shortest containing directed cycle", y = "Core edges"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        plot.title = element_text(face = "bold"))

fig <- patchwork::wrap_plots(p_domain, p_cycle, ncol = 2, widths = c(1, 1)) +
  patchwork::plot_annotation(
    caption = "Feedback is distributed across a large cyclic core rather than concentrated in three-node closure."
  )

save_fig("scc_structure.png", fig, width = 11.0, height = 4.9, dpi = 600)

# ------------------------------------------------------------------------------
# 7. Workbook
# ------------------------------------------------------------------------------
readme <- tibble::tribble(
  ~item, ~value,
  "script", "R/37_scc_feedback_structure.R",
  "030C", "030C counts an induced class. Simple directed 3-cycles are listed in cycle_counts.",
  "scope", "Descriptive statistics of a static, unweighted graph. No null benchmark is applied.",
  "reciprocity mode", "Edge-based reciprocity (igraph default) and mode = 'ratio' are both reported."
)

wb <- createWorkbook()
sheets <- list(
  readme = readme,
  core_summary = core_summary,
  component_census = component_census,
  component_members = component_members,
  domain_composition = domain_composition,
  cycle_counts = cycle_counts,
  cycle_length_distribution = cycle_length_distribution,
  robustness = robustness,
  mh_position = mh_position
)
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]])
  freezePane(wb, nm, firstRow = TRUE)
}
out_xlsx <- file.path(CFG$out_tables, "scc_feedback_structure.xlsx")
saveWorkbook(wb, out_xlsx, overwrite = TRUE)

cat("\n--- Largest SCC ---\n"); print(as.data.frame(core_summary), row.names = FALSE)
cat("\n--- Domain composition ---\n"); print(as.data.frame(domain_composition), row.names = FALSE)
cat("\n--- Cycle counts ---\n"); print(as.data.frame(cycle_counts), row.names = FALSE)
cat("\n--- Robustness ---\n"); print(as.data.frame(robustness), row.names = FALSE)
cat("\n--- MH position ---\n"); print(as.data.frame(mh_position), row.names = FALSE)
cat("\nWrote:\n -", display_path(out_xlsx), "\n -",
    display_path(file.path(CFG$out_figs, "scc_structure.png")), "\n")
