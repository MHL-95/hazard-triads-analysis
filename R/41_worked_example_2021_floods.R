# ==============================================================================
# 41_worked_example_2021_floods.R
# Map the July 2021 floods in central Europe onto documented HIPs links and
# classify each triad. The script stops if a listed link is missing from the data.
# No null model is applied.
# Outputs: outputs/figures/worked_example_2021_floods.png
#          outputs/tables/worked_example_2021_floods.xlsx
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
source(file.path(bootstrap_root, "R", "01_shared.R"), local = TRUE, chdir = TRUE)

suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(igraph)
  library(ggplot2); library(ggraph); library(patchwork); library(openxlsx)
})

g <- g_hips
vname <- igraph::V(g)$name
vlabel <- igraph::V(g)$label_en
vdomain <- as.character(igraph::V(g)$domain)
A <- as.matrix(igraph::as_adjacency_matrix(g))

id_of <- function(label) {
  hit <- which(vlabel == label)
  if (length(hit) != 1L) stop("Label not uniquely found in HIPs: ", label)
  vname[hit]
}

# ------------------------------------------------------------------------------
# 1. Node set for the worked example, keyed by a short plotting handle
# ------------------------------------------------------------------------------
handles <- c(
  rain       = "Rain",
  fluvial    = "Fluvial (Riverine) Flooding",
  surface    = "Surface water Flooding",
  bridge     = "Bridge Failure",
  road       = "Road Traffic Accident",
  crit_infra = "Critical Infrastructure Failure",
  power      = "Power Outage / Blackout",
  water      = "Water Supply Failure",
  supply     = "Supply Chain Failure",
  financial  = "Financial Shock"
)
ids <- vapply(handles, id_of, character(1))
stopifnot(!anyNA(ids), length(unique(ids)) == length(ids))

# ------------------------------------------------------------------------------
# 2. Verify every plotted edge exists; stop if one is missing
# ------------------------------------------------------------------------------
claimed_edges <- tibble::tribble(
  ~from, ~to,
  "rain", "fluvial",
  "rain", "surface",
  "rain", "road",
  "fluvial", "surface",
  "fluvial", "bridge",
  "fluvial", "supply",
  "fluvial", "crit_infra",
  "fluvial", "road",
  "surface", "bridge",
  "surface", "supply",
  "surface", "crit_infra",
  "surface", "road",
  "bridge", "road",
  "road", "bridge",
  "crit_infra", "surface",
  "crit_infra", "power",
  "crit_infra", "water",
  "power", "supply",
  "power", "crit_infra",
  "supply", "financial",
  "supply", "crit_infra"
)

edge_check <- claimed_edges %>%
  dplyr::mutate(
    from_id = ids[from], to_id = ids[to],
    exists = A[cbind(from_id, to_id)] == 1
  )
if (any(!edge_check$exists)) {
  print(edge_check %>% dplyr::filter(!exists))
  stop("One or more claimed edges do not exist in the HIPs graph. Fix the ",
       "claimed_edges table above before proceeding -- do not plot an ",
       "unverified edge.")
}

# Also verify the induced subgraph on these 10 nodes contains NO other edges
# beyond what is claimed, so the diagram is not silently incomplete.
sub <- igraph::induced_subgraph(g, ids)
sub_el <- igraph::as_edgelist(sub, names = TRUE)
sub_pairs <- paste(sub_el[, 1], sub_el[, 2])
claimed_pairs <- paste(edge_check$from_id, edge_check$to_id)
missing_from_diagram <- setdiff(sub_pairs, claimed_pairs)
if (length(missing_from_diagram)) {
  cat("NOTE: edges present in HIPs among these 10 nodes but not in the diagram:\n")
  for (p in missing_from_diagram) {
    parts <- strsplit(p, " ")[[1]]
    cat("  ", vlabel[match(parts[1], vname)], "->", vlabel[match(parts[2], vname)], "\n")
  }
}
stopifnot(igraph::ecount(sub) == nrow(edge_check))  # diagram is exhaustive for this node set

# ------------------------------------------------------------------------------
# 3. Classify every 3-node window along the two illustrated cascades
# ------------------------------------------------------------------------------
classify <- function(h1, h2, h3) {
  trip <- ids[c(h1, h2, h3)]
  s <- igraph::induced_subgraph(g, trip)
  cen <- as.numeric(igraph::triad_census(s))
  cls <- TRIAD_NAMES[which(cen > 0)]
  tibble::tibble(
    window = paste(handles[h1], handles[h2], handles[h3], sep = " -> "),
    class = cls
  )
}
windows <- dplyr::bind_rows(
  classify("rain", "fluvial", "crit_infra"),
  classify("fluvial", "crit_infra", "power"),
  classify("crit_infra", "power", "supply"),
  classify("power", "supply", "financial")
)

# ------------------------------------------------------------------------------
# 4. Check for absent vocabulary: casualty / insurance nodes (inventory bound)
# ------------------------------------------------------------------------------
absent_search <- nodes %>%
  dplyr::filter(grepl("Fatalit|Injury|Death|Casualt|Insurance|Mortality",
                      label_en, ignore.case = TRUE))
absent_note <- if (nrow(absent_search) == 0) {
  "No node in the HIPs vocabulary corresponds to human casualties, fatalities, injuries or insurance. The documented chain stops at 'Financial Shock'."
} else {
  paste("Matching nodes found:", paste(absent_search$label_en, collapse = "; "))
}

# ------------------------------------------------------------------------------
# 5. Manual layout: left-to-right cascade, not force-directed
#    (a worked example is meant to be read as a narrative, not explored)
# ------------------------------------------------------------------------------
coords <- tibble::tribble(
  ~handle,      ~x,  ~y,
  "rain",        0,   1,
  "fluvial",     1,  1.6,
  "surface",     1,  0.4,
  "bridge",      2,   1.0,
  "road",        2,   0.0,
  "crit_infra",  3,   1.0,
  "power",       4,   1.6,
  "water",       4,   0.4,
  "supply",      5,   1.0,
  "financial",   6,   1.0
)
coords$id <- ids[coords$handle]
coords$label <- vlabel[match(coords$id, vname)]
coords$domain <- vdomain[match(coords$id, vname)]

edge_check <- edge_check %>%
  dplyr::mutate(
    mutual = A[cbind(to_id, from_id)] == 1,   # reverse edge also exists
    edge_role = dplyr::case_when(
      mutual ~ "Reciprocal (mutual dyad)",
      TRUE ~ "Asymmetric"
    )
  )

short_lab <- c(
  rain = "Rain", fluvial = "Fluvial\nflooding", surface = "Surface water\nflooding",
  bridge = "Bridge\nfailure", road = "Road traffic\naccident",
  crit_infra = "Critical infra.\nfailure", power = "Power outage\n/ blackout",
  water = "Water supply\nfailure", supply = "Supply chain\nfailure",
  financial = "Financial\nshock"
)
coords$short <- short_lab[coords$handle]
# Label placement: below the marker by default. "bridge" sits in the band the
# reciprocal arcs sweep through, so its label goes above instead.
coords$lab_above <- coords$handle %in% c("bridge")

# ------------------------------------------------------------------------------
# 5. Panel (a): overview subgraph
#    Labels sit OUTSIDE the node markers. Drawing them inside the circles let
#    long labels spill past the marker, where passing edges cut through the text;
#    edge capping works on the marker radius, not the text box.
# ------------------------------------------------------------------------------
sub_plot <- igraph::graph_from_data_frame(
  edge_check %>% dplyr::transmute(from = from_id, to = to_id),
  directed = TRUE,
  vertices = coords %>% dplyr::transmute(name = id, short, domain, lab_above)
)
igraph::E(sub_plot)$mutual <- edge_check$mutual

lay <- coords[match(igraph::V(sub_plot)$name, coords$id), ]
layout_obj <- ggraph::create_layout(sub_plot, layout = "manual", x = lay$x, y = lay$y)

p_overview <- ggraph(layout_obj) +
  geom_edge_parallel(
    aes(colour = mutual, edge_width = mutual),
    arrow = arrow(length = unit(2.2, "mm"), type = "closed"),
    start_cap = circle(3.6, "mm"), end_cap = circle(3.6, "mm"),
    alpha = 0.9
  ) +
  scale_edge_colour_manual(
    values = c(`FALSE` = "grey55", `TRUE` = "#e1585d"),
    labels = c(`FALSE` = "Asymmetric", `TRUE` = "Reciprocal (mutual dyad)"),
    name = NULL
  ) +
  scale_edge_width_manual(values = c(`FALSE` = 0.5, `TRUE` = 0.8), guide = "none") +
  geom_node_point(aes(fill = domain), shape = 21, size = 7, colour = "white", stroke = 1.0) +
  geom_node_text(
    aes(label = short, vjust = ifelse(lab_above, 0, 1),
        y = y + ifelse(lab_above, 0.19, -0.19)),
    size = 2.5, lineheight = 0.9, colour = "grey15"
  ) +
  scale_fill_manual(values = domain_colors, name = "Domain") +
  coord_cartesian(xlim = c(-0.45, 6.55), ylim = c(-0.62, 1.95), clip = "off") +
  guides(edge_colour = guide_legend(order = 1, override.aes = list(edge_width = 1.1)),
         fill = guide_legend(order = 2, override.aes = list(size = 5))) +
  labs(
    title = "a   Documented HIPs subgraph for the July 2021 floods in central Europe",
    subtitle = "Every arrow is a relation recorded in the HIPs inventory; none is inferred from the event narrative."
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "top", legend.box = "horizontal",
    legend.text = element_text(size = 8),
    plot.title = element_text(face = "bold", hjust = 0, size = 11.5),
    plot.subtitle = element_text(hjust = 0, size = 8.3, colour = "grey35",
                                 margin = margin(b = 6))
  )

# ------------------------------------------------------------------------------
# 6. Panel (b): one representative instance of every triad class present
#    The 10-node subgraph realises 9 of the 13 connected classes. Showing one
#    exemplar per class with its instance count is readable; showing all 39
#    connected triads in a row is not.
# ------------------------------------------------------------------------------
vn_sub <- igraph::V(sub)$name
all_tri <- list()
for (a in 1:8) for (b in (a + 1):9) for (cc in (b + 1):10) {
  trip <- vn_sub[c(a, b, cc)]
  s3 <- igraph::induced_subgraph(sub, trip)
  cen <- as.numeric(igraph::triad_census(s3))
  cls <- TRIAD_NAMES[which(cen > 0)]
  if (cls %in% DISCONNECTED_TRIAD_NAMES) next
  all_tri[[length(all_tri) + 1L]] <- tibble::tibble(class = cls, n1 = trip[1], n2 = trip[2], n3 = trip[3])
}
all_tri <- dplyr::bind_rows(all_tri)
class_counts <- all_tri %>% dplyr::count(class, name = "n_instances")

# Prefer an exemplar that includes a main-cascade node, so the panels stay tied
# to the narrative rather than showing peripheral combinations.
core_ids <- ids[c("crit_infra", "power", "supply", "fluvial")]
reps <- all_tri %>%
  dplyr::mutate(core_hits = (n1 %in% core_ids) + (n2 %in% core_ids) + (n3 %in% core_ids)) %>%
  dplyr::arrange(class, dplyr::desc(core_hits)) %>%
  dplyr::group_by(class) %>% dplyr::slice_head(n = 1) %>% dplyr::ungroup() %>%
  dplyr::left_join(class_counts, by = "class") %>%
  dplyr::arrange(match(class, TRIAD_NAMES))

tri_xy <- tibble::tibble(slot = 1:3, x = c(0.5, 0.06, 0.94), y = c(0.92, 0.16, 0.16))

shorten <- function(x0, y0, x1, y1, r = 0.17) {
  dx <- x1 - x0; dy <- y1 - y0; L <- sqrt(dx^2 + dy^2)
  list(x0 = x0 + dx / L * r, y0 = y0 + dy / L * r,
       x1 = x1 - dx / L * r, y1 = y1 - dy / L * r)
}

node_rows <- list(); edge_rows <- list()
for (i in seq_len(nrow(reps))) {
  trip <- c(reps$n1[i], reps$n2[i], reps$n3[i])
  facet <- sprintf("%s  (n = %d)", reps$class[i], reps$n_instances[i])
  hnd <- names(ids)[match(trip, ids)]
  node_rows[[i]] <- tibble::tibble(
    facet = facet, slot = 1:3, x = tri_xy$x, y = tri_xy$y,
    domain = vdomain[match(trip, vname)],
    lab = short_lab[hnd],
    # Slot 1 is the apex; its edges run downward, so its label goes above.
    lab_y = tri_xy$y + c(0.12, -0.11, -0.11),
    lab_vjust = c(0, 1, 1)
  )
  for (a in 1:3) for (b in 1:3) {
    if (a == b) next
    if (A[trip[a], trip[b]] != 1) next
    mut <- A[trip[b], trip[a]] == 1
    off <- if (mut) 0.045 else 0
    dx <- tri_xy$x[b] - tri_xy$x[a]; dy <- tri_xy$y[b] - tri_xy$y[a]
    L <- sqrt(dx^2 + dy^2); px <- -dy / L * off; py <- dx / L * off
    seg <- shorten(tri_xy$x[a] + px, tri_xy$y[a] + py, tri_xy$x[b] + px, tri_xy$y[b] + py)
    edge_rows[[length(edge_rows) + 1L]] <- tibble::tibble(
      facet = facet, x0 = seg$x0, y0 = seg$y0, x1 = seg$x1, y1 = seg$y1, mutual = mut
    )
  }
}
node_df <- dplyr::bind_rows(node_rows)
edge_df <- dplyr::bind_rows(edge_rows)
facet_levels <- vapply(seq_len(nrow(reps)),
  function(i) sprintf("%s  (n = %d)", reps$class[i], reps$n_instances[i]), character(1))
node_df$facet <- factor(node_df$facet, levels = facet_levels)
edge_df$facet <- factor(edge_df$facet, levels = facet_levels)

p_triads <- ggplot() +
  geom_segment(
    data = edge_df,
    aes(x = x0, y = y0, xend = x1, yend = y1, colour = mutual, linewidth = mutual),
    arrow = arrow(length = unit(1.7, "mm"), type = "closed"), lineend = "round"
  ) +
  geom_point(data = node_df, aes(x = x, y = y, fill = domain),
             shape = 21, size = 5.4, colour = "white", stroke = 0.8) +
  geom_text(data = node_df, aes(x = x, y = lab_y, label = lab, vjust = lab_vjust),
            size = 1.85, lineheight = 0.9, colour = "grey20") +
  scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = "#e1585d"), guide = "none") +
  scale_linewidth_manual(values = c(`FALSE` = 0.45, `TRUE` = 0.7), guide = "none") +
  scale_fill_manual(values = domain_colors, guide = "none") +
  facet_wrap(~ facet, nrow = 1) +
  coord_cartesian(xlim = c(-0.16, 1.16), ylim = c(-0.34, 1.30), clip = "off") +
  labs(
    title = sprintf("b   The %d connected triads in this subgraph fall into %d of the 13 connected classes",
                    nrow(all_tri), nrow(reps)),
    subtitle = "One representative instance per class; n gives how many instances of that class this subgraph contains."
  ) +
  theme_void(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold", size = 8.4, margin = margin(b = 3)),
    panel.spacing = unit(2, "pt"),
    plot.title = element_text(face = "bold", hjust = 0, size = 11.5),
    plot.subtitle = element_text(hjust = 0, size = 8.3, colour = "grey35",
                                 margin = margin(b = 4))
  )

# The SI figure uses these same panels with manuscript styling.
if (!isTRUE(get0("flood_plots_only", inherits = FALSE))) {
  p <- p_overview / p_triads +
    patchwork::plot_layout(heights = c(1.5, 1)) +
    patchwork::plot_annotation(
      caption = paste(
        "Real-world correspondence: Mohr et al. (2023). Topology is taken entirely from the HIPs inventory, not from the event account.",
        "No node for human casualties, injuries or insurance exists anywhere in the HIPs vocabulary; the documented chain stops at Financial Shock.",
        sep = "\n"
      ),
      theme = theme(plot.caption = element_text(hjust = 0, size = 7.8, colour = "grey40"))
    )

  save_fig("worked_example_2021_floods.png", p, width = 13.2, height = 8.2, dpi = 600)

  # ------------------------------------------------------------------------------
  # 6. Workbook
  # ------------------------------------------------------------------------------
  readme <- tibble::tribble(
    ~item, ~value,
    "script", "R/41_worked_example_2021_floods.R",
    "contents", "HIPs links among ten hazards related to the July 2021 floods in central Europe. All links come from data/raw/edges_0920.xlsx.",
    "triad class", "igraph::triad_census() on each induced three-node subgraph.",
    "event source", "Mohr et al. (2023).",
    "scope", "Illustration only; no null model is applied.",
    "casualty and insurance", absent_note
  )

  wb <- createWorkbook()
  sheets <- list(
    readme = readme,
    edges_verified = edge_check %>% dplyr::select(from, to, from_id, to_id, exists, mutual, edge_role),
    triad_window_classes = windows,
    triad_class_counts = class_counts,
    all_connected_triads = all_tri %>%
      dplyr::transmute(
        class,
        node_1 = vlabel[match(n1, vname)],
        node_2 = vlabel[match(n2, vname)],
        node_3 = vlabel[match(n3, vname)]
      ) %>%
      dplyr::arrange(match(class, TRIAD_NAMES), node_1, node_2, node_3),
    node_handles = coords %>% dplyr::select(handle, id, label, domain),
    casualty_insurance_search = if (nrow(absent_search)) absent_search else
      tibble::tibble(id = character(), label_en = character(), domain = character())
  )
  for (nm in names(sheets)) {
    addWorksheet(wb, nm); writeData(wb, nm, sheets[[nm]]); freezePane(wb, nm, firstRow = TRUE)
  }
  out_xlsx <- file.path(CFG$out_tables, "worked_example_2021_floods.xlsx")
  saveWorkbook(wb, out_xlsx, overwrite = TRUE)

  cat("\n--- Triad window classes ---\n")
  print(as.data.frame(windows), row.names = FALSE)
  cat("\n--- Inventory-bound check ---\n"); cat(absent_note, "\n")
  cat("\nWrote:\n -", display_path(out_xlsx), "\n -",
      display_path(file.path(CFG$out_figs, "worked_example_2021_floods.png")), "\n")
}
