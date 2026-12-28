# MH-origin intermediaries and composite influence for Supplementary Data S1.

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

non_mh_nodes <- setdiff(V(g_hips)$name, mh_node_ids)

if (file.exists(CFG$out_amp_rds)) {
  cat("\nFound cached amp_counts, loading.\n")
  amp_counts <- readRDS(CFG$out_amp_rds)
  
} else {
  cat("\nCounting intermediaries on unweighted shortest paths...\n")
  
  amp_counts <- data.frame(
    node = non_mh_nodes,
    count = 0L,
    stringsAsFactors = FALSE
  )
  
  total_mh <- length(mh_node_ids)
  
  for (i in seq_along(mh_node_ids)) {
    mh <- mh_node_ids[i]
    if (i %% 5 == 0 || i == total_mh) {
      cat(sprintf("\rProgress: %d/%d (%.1f%%)", i, total_mh, 100*i/total_mh))
    }
    
    spaths <- suppressWarnings(
      shortest_paths(g_hips, from = mh, to = V(g_hips), mode = "out")$vpath
    )
    
    for (p in spaths) {
      if (length(p) > 2) {
        intermediates <- V(g_hips)[p]$name[-c(1, length(p))]
        intermediates <- intermediates[intermediates %in% non_mh_nodes]
        if (length(intermediates) > 0) {
          idx <- match(intermediates, amp_counts$node)
          amp_counts$count[idx] <- amp_counts$count[idx] + 1L
        }
      }
    }
  }
  
  saveRDS(amp_counts, CFG$out_amp_rds)
}
write.csv(amp_counts, CFG$out_amp_csv, row.names = FALSE, fileEncoding = "UTF-8")

# Composite influence
centrality_tbl <- analyze_centrality(g_hips) %>% left_join(nodes, by = "id")

metrics <- c("in_degree","out_degree","page_rank","betweenness","closeness","authority_score","hub_score")

mh_tbl <- centrality_tbl %>%
  filter(id %in% mh_node_ids) %>%
  mutate(across(all_of(metrics), as.numeric))

zscore <- function(x) {
  x <- as.numeric(x)
  mu <- mean(x, na.rm = TRUE)
  sdv <- sd(x, na.rm = TRUE)
  if (!is.finite(sdv) || sdv == 0) return(rep(0, length(x)))
  (x - mu) / sdv
}

mh_z <- mh_tbl
for (m in metrics) mh_z[[paste0(m, "_z")]] <- zscore(mh_tbl[[m]])

mh_z <- mh_z %>%
  rowwise() %>%
  mutate(composite_influence = sum(c_across(ends_with("_z")), na.rm = TRUE)) %>%
  ungroup() %>%
  arrange(desc(composite_influence))

# CSV for Excel (UTF-8 with BOM)
readr::write_excel_csv(
  mh_z,
  file.path(CFG$out_tables, "MH_composite_influence_table.csv")
)
