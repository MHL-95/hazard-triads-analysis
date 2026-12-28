# ==============================================================================
# 38_021c_joint_domain_roles.R
# Count source-relay-sink domain combinations across induced 021C chains
# (i -> j -> k, with no other arc among the three nodes).
# Output: outputs/tables/021c_joint_domains.xlsx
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
})

g <- g_hips
vname <- igraph::V(g)$name
vlabel <- igraph::V(g)$label_en
vdomain <- as.character(igraph::V(g)$domain)
n_v <- length(vname)

A <- as.matrix(igraph::as_adjacency_matrix(g))
diag(A) <- 0
A_asym <- A & !t(A)      # arcs without a reverse counterpart
adjacent <- (A | t(A))   # adjacency ignoring direction

# ------------------------------------------------------------------------------
# 1. Enumerate every 021C chain
# ------------------------------------------------------------------------------
rows <- vector("list", 0)
for (j in seq_len(n_v)) {
  ins <- which(A_asym[, j])
  outs <- which(A_asym[j, ])
  if (!length(ins) || !length(outs)) next
  for (i in ins) {
    for (k in outs) {
      if (i == k) next
      if (adjacent[i, k]) next   # symmetric, so one test covers both directions
      rows[[length(rows) + 1L]] <- c(i, j, k)
    }
  }
}
M <- do.call(rbind, rows)

chains <- tibble::tibble(
  source_id    = vname[M[, 1]],
  source_label = vlabel[M[, 1]],
  source_domain = vdomain[M[, 1]],
  relay_id     = vname[M[, 2]],
  relay_label  = vlabel[M[, 2]],
  relay_domain = vdomain[M[, 2]],
  sink_id      = vname[M[, 3]],
  sink_label   = vlabel[M[, 3]],
  sink_domain  = vdomain[M[, 3]]
) %>%
  dplyr::mutate(
    domain_triple = paste(source_domain, relay_domain, sink_domain, sep = " -> "),
    contains_mh   = source_domain == "MH" | relay_domain == "MH" | sink_domain == "MH",
    contains_aggregate = grepl("Several Hazards", source_label, fixed = TRUE) |
      grepl("Several Hazards", relay_label, fixed = TRUE) |
      grepl("Several Hazards", sink_label, fixed = TRUE)
  )

census_021c <- as.numeric(igraph::triad_census(g))[6]
stopifnot(nrow(chains) == census_021c)
stopifnot(nrow(dplyr::distinct(chains, source_id, relay_id, sink_id)) == nrow(chains))

n_chains <- nrow(chains)

# ------------------------------------------------------------------------------
# 2. Joint distribution over all 512 domain triples, with feasibility
# ------------------------------------------------------------------------------
domains <- sort(unique(vdomain))
el <- igraph::as_edgelist(g)
mixing <- table(
  factor(vdomain[match(el[, 1], vname)], levels = domains),
  factor(vdomain[match(el[, 2], vname)], levels = domains)
)

joint_all <- tidyr::expand_grid(
  source_domain = domains, relay_domain = domains, sink_domain = domains
) %>%
  dplyr::mutate(
    # Necessary condition under a null preserving the ordered domain mixing
    # matrix: both required edge types must exist in the observed network.
    feasible_under_mixing = mixing[cbind(source_domain, relay_domain)] > 0 &
      mixing[cbind(relay_domain, sink_domain)] > 0
  ) %>%
  dplyr::left_join(
    chains %>% dplyr::count(source_domain, relay_domain, sink_domain, name = "n"),
    by = c("source_domain", "relay_domain", "sink_domain")
  ) %>%
  tidyr::replace_na(list(n = 0L)) %>%
  dplyr::mutate(pct_of_all = 100 * n / n_chains) %>%
  dplyr::arrange(dplyr::desc(n))

support <- tibble::tribble(
  ~measure, ~value,
  "Total 021C chains", as.character(n_chains),
  "Formal Cartesian product of domains (8^3)", as.character(length(domains)^3),
  "Ordered domain-pair cells with at least one edge",
    sprintf("%d of %d", sum(mixing > 0), length(domains)^2),
  "Domain triples feasible under the observed mixing matrix",
    as.character(sum(joint_all$feasible_under_mixing)),
  "Domain triples impossible under the observed mixing matrix",
    as.character(sum(!joint_all$feasible_under_mixing)),
  "Domain triples realised", as.character(sum(joint_all$n > 0)),
  "Realised as a share of feasible",
    sprintf("%.1f%%", 100 * sum(joint_all$n > 0) / sum(joint_all$feasible_under_mixing)),
  "Note", "Feasible means that both required domain pairs occur in the network."
)

# ------------------------------------------------------------------------------
# 3. Marginal occupancy (labelled as marginal)
# ------------------------------------------------------------------------------
marginals <- dplyr::bind_rows(
  chains %>% dplyr::count(domain = source_domain) %>% dplyr::mutate(position = "source"),
  chains %>% dplyr::count(domain = relay_domain) %>% dplyr::mutate(position = "relay"),
  chains %>% dplyr::count(domain = sink_domain) %>% dplyr::mutate(position = "sink")
) %>%
  tidyr::complete(position, domain = domains, fill = list(n = 0L)) %>%
  dplyr::mutate(pct = 100 * n / n_chains) %>%
  dplyr::select(position, domain, n, pct) %>%
  dplyr::arrange(factor(position, levels = c("source", "relay", "sink")), dplyr::desc(n))

stopifnot(all(abs(
  marginals %>% dplyr::group_by(position) %>% dplyr::summarise(s = sum(n), .groups = "drop") %>%
    dplyr::pull(s) - n_chains
) < 0.5))

# TL relay share for all chains and for chains containing an MH hazard.
mh_chains <- chains %>% dplyr::filter(contains_mh)
tl_share <- tibble::tribble(
  ~population, ~chains, ~tl_relay, ~pct,
  "All 021C chains", n_chains,
    sum(chains$relay_domain == "TL"),
    100 * sum(chains$relay_domain == "TL") / n_chains,
  "021C chains containing at least one MH hazard", nrow(mh_chains),
    sum(mh_chains$relay_domain == "TL"),
    100 * sum(mh_chains$relay_domain == "TL") / nrow(mh_chains)
)

# ------------------------------------------------------------------------------
# 4. Is the relay layer dominated by a few nodes?
# ------------------------------------------------------------------------------
relay_nodes <- chains %>%
  dplyr::count(relay_id, relay_label, relay_domain, name = "chains_as_relay") %>%
  dplyr::arrange(dplyr::desc(chains_as_relay)) %>%
  dplyr::mutate(
    pct_of_all = 100 * chains_as_relay / n_chains,
    cumulative_pct = cumsum(pct_of_all)
  )

relay_concentration <- tibble::tribble(
  ~measure, ~value,
  "Distinct nodes appearing as relay", as.character(nrow(relay_nodes)),
  "Share of chains carried by the top 5 relays",
    sprintf("%.1f%%", relay_nodes$cumulative_pct[min(5, nrow(relay_nodes))]),
  "Share of chains carried by the top 10 relays",
    sprintf("%.1f%%", relay_nodes$cumulative_pct[min(10, nrow(relay_nodes))]),
  "Share of chains carried by the top 20 relays",
    sprintf("%.1f%%", relay_nodes$cumulative_pct[min(20, nrow(relay_nodes))]),
  "Gini of relay participation", sprintf("%.3f", gini_coefficient(relay_nodes$chains_as_relay)),
  "Distinct TL nodes appearing as relay",
    as.character(sum(relay_nodes$relay_domain == "TL")),
  "Share of TL-relay chains carried by the top 5 TL relays",
    sprintf("%.1f%%", {
      tl <- relay_nodes %>% dplyr::filter(relay_domain == "TL")
      100 * sum(head(tl$chains_as_relay, 5)) / sum(tl$chains_as_relay)
    })
)

# ------------------------------------------------------------------------------
# 5. Named representative pathways for the leading domain triples
# ------------------------------------------------------------------------------
top_triples <- joint_all %>% dplyr::filter(n > 0) %>% dplyr::slice_head(n = 20)

representative <- chains %>%
  dplyr::semi_join(top_triples, by = c("source_domain", "relay_domain", "sink_domain")) %>%
  dplyr::group_by(source_domain, relay_domain, sink_domain) %>%
  dplyr::arrange(source_label, relay_label, sink_label, .by_group = TRUE) %>%
  dplyr::slice_head(n = 3) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(
    joint_all %>% dplyr::select(source_domain, relay_domain, sink_domain, n),
    by = c("source_domain", "relay_domain", "sink_domain")
  ) %>%
  dplyr::arrange(dplyr::desc(n), source_label) %>%
  dplyr::mutate(pathway = paste(source_label, relay_label, sink_label, sep = " -> ")) %>%
  dplyr::select(domain_triple, chains_in_triple = n, pathway,
                source_label, relay_label, sink_label)

# ------------------------------------------------------------------------------
# 6. Check selected pathways
# ------------------------------------------------------------------------------
classify_triple <- function(labels) {
  idx <- match(labels, vlabel)
  if (anyNA(idx)) {
    return(list(
      status = "node not in HIPs",
      detail = paste0("missing: ", paste(labels[is.na(idx)], collapse = "; ")),
      class = NA_character_
    ))
  }
  sub <- igraph::induced_subgraph(g, idx)
  cen <- as.numeric(igraph::triad_census(sub))
  list(
    status = "all three nodes present",
    detail = sprintf("a->b %d, b->c %d, a->c %d",
                     A[idx[1], idx[2]], A[idx[2], idx[3]], A[idx[1], idx[3]]),
    class = TRIAD_NAMES[which(cen > 0)]
  )
}

selected_pathways <- dplyr::bind_rows(
  lapply(list(
    c("Tropical Cyclone", "Storm Surge", "Coastal Flooding"),
    c("Drought", "Crop Failure", "Food Insecurity"),
    c("Wildfires", "Power Outage / Blackout", "Emergency Telecommunications Failure"),
    c("Wildfires", "Power Outage / Blackout", "Radio and other Telecommunication Failures")
  ), function(lab) {
    r <- classify_triple(lab)
    tibble::tibble(
      proposed_pathway = paste(lab, collapse = " -> "),
      status = r$status,
      edges_present = r$detail,
      induced_class = if (is.na(r$class[1])) NA_character_ else r$class[1],
      is_021C = identical(r$class[1], "021C")
    )
  })
)

# Search node names for food and agriculture terms.
agri_search <- nodes %>%
  dplyr::filter(grepl("food|agri|famine|crop|nutri|harvest|livestock|pest",
                      label_en, ignore.case = TRUE)) %>%
  dplyr::select(id, label_en, domain)

societal_nodes <- nodes %>%
  dplyr::filter(as.character(domain) == "SO") %>%
  dplyr::select(id, label_en)

# ------------------------------------------------------------------------------
# 7. Aggregate-node sensitivity
# ------------------------------------------------------------------------------
agg_sensitivity <- tibble::tribble(
  ~measure, ~value,
  "Chains containing an aggregate node",
    sprintf("%d (%.2f%%)", sum(chains$contains_aggregate),
            100 * sum(chains$contains_aggregate) / n_chains),
  "TL relay share, all chains",
    sprintf("%.2f%%", 100 * mean(chains$relay_domain == "TL")),
  "TL relay share, aggregate chains excluded",
    sprintf("%.2f%%", 100 * mean(chains$relay_domain[!chains$contains_aggregate] == "TL")),
  "Realised domain triples, aggregate chains excluded",
    as.character(nrow(dplyr::distinct(
      chains[!chains$contains_aggregate, ],
      source_domain, relay_domain, sink_domain
    )))
)

# ------------------------------------------------------------------------------
# 8. Workbook
# ------------------------------------------------------------------------------
readme <- tibble::tribble(
  ~item, ~value,
  "script", "R/38_021c_joint_domain_roles.R",
  "021C definition", "induced: two asymmetric arcs, no mutual dyad, i -> j -> k",
  "validation", "total equals igraph::triad_census() class 021C",
  "joint_all_512", "Counts for all 512 source-relay-sink combinations. 288 are feasible under the observed mixing matrix.",
  "marginals", "Domain shares for each position.",
  "tl_relay_share", "Technological relay shares for all chains and for chains containing an MH hazard."
)

wb <- createWorkbook()
sheets <- list(
  readme = readme,
  support_summary = support,
  joint_all_512 = joint_all,
  joint_realised = joint_all %>% dplyr::filter(n > 0),
  marginals = marginals,
  tl_relay_share = tl_share,
  relay_concentration = relay_concentration,
  relay_nodes = relay_nodes,
  representative_pathways = representative,
  selected_pathways = selected_pathways,
  agri_food_node_search = agri_search,
  societal_nodes = societal_nodes,
  aggregate_sensitivity = agg_sensitivity,
  all_chains = chains
)
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]])
  freezePane(wb, nm, firstRow = TRUE)
}
out_xlsx <- file.path(CFG$out_tables, "021c_joint_domains.xlsx")
saveWorkbook(wb, out_xlsx, overwrite = TRUE)

cat("\n--- Support ---\n"); print(as.data.frame(support), row.names = FALSE)
cat("\n--- Top 12 joint domain triples ---\n")
joint_all %>% dplyr::filter(n > 0) %>% dplyr::slice_head(n = 12) %>%
  dplyr::mutate(pct_of_all = round(pct_of_all, 2)) %>%
  as.data.frame() %>% print(row.names = FALSE)
cat("\n--- TL relay share by population ---\n"); print(as.data.frame(tl_share), row.names = FALSE)
cat("\n--- Relay concentration ---\n"); print(as.data.frame(relay_concentration), row.names = FALSE)
cat("\n--- Selected pathways ---\n"); print(as.data.frame(selected_pathways), row.names = FALSE)
cat("\nWrote:\n -", display_path(out_xlsx), "\n")
