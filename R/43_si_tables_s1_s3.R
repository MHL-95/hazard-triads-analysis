# ==============================================================================
# 43_si_tables_s1_s3.R
# Export SI Tables S1 (network properties), S2 (centrality summary) and S3 (the
# five fully reciprocal triads).
# Output: outputs/tables/SI_Tables_S1_S3.xlsx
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
  library(openxlsx)
})

g <- g_hips
A <- as.matrix(as_adjacency_matrix(g, sparse = FALSE)) > 0
domain <- as.character(V(g)$domain)
label <- V(g)$label_en
n <- vcount(g)
e <- ecount(g)
count_pct <- function(x, total, digits = 1) {
  sprintf("%s (%.*f%%)", format(x, big.mark = ","), digits, 100 * x / total)
}

# Table S1
census <- setNames(as.numeric(triad_census(g)), TRIAD_NAMES)
connected <- sum(census[CONNECTED_TRIAD_NAMES])
open_021 <- sum(census[c("021D", "021U", "021C")])
ends <- as_edgelist(g, names = FALSE)
cross <- sum(domain[ends[, 1]] != domain[ends[, 2]])
din <- degree(g, mode = "in")
dout <- degree(g, mode = "out")
top <- function(d) sprintf("%d (%s)", as.integer(max(d)), paste(label[d == max(d)], collapse = "; "))
table_s1 <- data.frame(
  property = c("Nodes (N)", "Directed edges (E)", "Hazard domains", "MH nodes", "TL nodes",
               "Cross-domain edges", "Within-domain edges", "Density", "Reciprocity",
               "Mean in-/out-degree", "Max in-degree", "Max out-degree", "Total possible triads",
               "Connected triads", "Open 021 triads (share of connected)", "030C", "300"),
  value = c(n, format(e, big.mark = ","), length(unique(domain)),
            count_pct(sum(domain == "MH"), n), count_pct(sum(domain == "TL"), n),
            count_pct(cross, e), count_pct(e - cross, e),
            sprintf("%.4f", edge_density(g)), sprintf("%.4f", reciprocity(g)),
            sprintf("%.2f", e / n), top(din), top(dout),
            format(choose(n, 3), big.mark = ","), count_pct(connected, choose(n, 3), 2),
            count_pct(open_021, connected, 2), census[["030C"]], census[["300"]])
)

# Table S2
metrics <- c("in_degree", "out_degree", "page_rank", "betweenness", "closeness",
             "authority_score", "hub_score")
centrality <- analyze_centrality(g)
table_s2 <- do.call(rbind, lapply(metrics, function(m) {
  x <- as.numeric(centrality[[m]])
  data.frame(metric = m, mean = mean(x), median = median(x), min = min(x), max = max(x), sd = sd(x))
}))

# Table S3: triangles in the graph of mutual dyads
mutual <- graph_from_adjacency_matrix(A & t(A), mode = "undirected")
tri <- matrix(as.integer(triangles(mutual)), ncol = 3, byrow = TRUE)
stopifnot(nrow(tri) == census[["300"]])
table_s3 <- do.call(rbind, lapply(seq_len(nrow(tri)), function(i) {
  v <- tri[i, ][order(domain[tri[i, ]], label[tri[i, ]])]
  data.frame(hazard_a = label[v[1]], hazard_b = label[v[2]], hazard_c = label[v[3]],
             domains = paste(domain[v], collapse = " | "))
}))
table_s3 <- table_s3[do.call(order, table_s3), ]

out <- file.path(CFG$out_tables, "SI_Tables_S1_S3.xlsx")
write.xlsx(list(Table_S1 = table_s1, Table_S2 = table_s2, Table_S3 = table_s3), out, overwrite = TRUE)
cat("Wrote", display_path(out), "\n")
