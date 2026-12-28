# ==============================================================================
# 31d_global_domainmix_null.R
# Sample Deg+Mix (N3), which fixes in-degree, out-degree and global domain mixing.
# Run from the project root:
#   N3_MODE=pilot N3_FACTOR=20 N3_DRAWS=100 Rscript R/31d_global_domainmix_null.R
#   N3_MODE=production N3_FACTOR=100 N3_DRAWS=2500 Rscript R/31d_global_domainmix_null.R
# ==============================================================================

local({
  suppressPackageStartupMessages({
    library(igraph)
    library(openxlsx)
    library(Rcpp)
  })

  root <- getwd()
  if (!file.exists(file.path(root, "data/raw/nodes_0920.xlsx")))
    stop("Run from HIPs_network_project root")
  env <- environment()
  source(file.path(root, "R/39_reciprocity_validation.R"), local = env)
  Rcpp::sourceCpp(file.path(root, "R/31d_global_domainmix_kernel.cpp"), env = env)

  classes <- c("003","012","102","021D","021U","021C","111D","111U",
               "030T","030C","201","120D","120U","120C","210","300")
  connected_idx <- match(setdiff(classes, c("003", "012", "102")), classes)
  closed_idx <- match(c("030T","030C","120D","120U","120C","210","300"), classes)

  nodes <- read.xlsx(file.path(root, "data/raw/nodes_0920.xlsx"))
  edges_df <- unique(read.xlsx(file.path(root, "data/raw/edges_0920.xlsx"))[, c("source", "target")])
  edges_df <- edges_df[edges_df$source != edges_df$target, ]
  g <- simplify(graph_from_data_frame(edges_df, directed = TRUE,
                                      vertices = nodes[, c("id", "label_en", "domain")]))
  stopifnot(vcount(g) == 244L, ecount(g) == 1857L, is_simple(g))
  obs <- as.numeric(triad_census(g)); names(obs) <- classes
  n <- vcount(g); m <- ecount(g)
  domains <- sort(unique(V(g)$domain))
  dom <- match(V(g)$domain, domains)
  nd <- length(domains)
  edge0 <- matrix(as.integer(as_edgelist(g, names = FALSE)), ncol = 2)
  ref_in <- as.integer(degree(g, mode = "in"))
  ref_out <- as.integer(degree(g, mode = "out"))
  A0 <- as.matrix(as_adjacency_matrix(g, sparse = FALSE)); storage.mode(A0) <- "integer"

  mixing <- function(el) {
    tabulate((dom[el[, 1]] - 1L) * nd + dom[el[, 2]], nbins = nd^2)
  }
  node_domain_profile <- function(B) {
    c(sapply(seq_len(nd), function(d) rowSums(B[, dom == d, drop = FALSE])),
      sapply(seq_len(nd), function(d) colSums(B[dom == d, , drop = FALSE])))
  }
  ref_mix <- mixing(edge0)
  ref_profile <- node_domain_profile(A0)
  ref_edge_keys <- edge0[, 1] + n * (edge0[, 2] - 1L)

  audit <- function(el, move) {
    gr <- graph_from_edgelist(el, directed = TRUE)
    if (vcount(gr) < n) gr <- add_vertices(gr, n - vcount(gr))
    stopifnot(vcount(gr) == n, ecount(gr) == m, is_simple(gr),
              identical(as.integer(degree(gr, mode = "in")), ref_in),
              identical(as.integer(degree(gr, mode = "out")), ref_out),
              identical(mixing(el), ref_mix))
    B <- as.matrix(as_adjacency_matrix(gr, sparse = FALSE)); storage.mode(B) <- "integer"
    census <- as.numeric(triad_census(gr)); names(census) <- classes
    mutual_degree <- rowSums(B * t(B))
    wedges <- sum(choose(ref_in + ref_out - mutual_degree, 2))
    triangles <- sum(census[closed_idx])
    connected <- sum(census[connected_idx])
    stopifnot(connected == wedges - 2 * triangles)
    keys <- el[, 1] + n * (el[, 2] - 1L)
    c(census,
      connected = connected,
      wedges = wedges,
      triangles = triangles,
      mutual_dyads = sum(mutual_degree) / 2,
      node_domain_l1 = sum(abs(node_domain_profile(B) - ref_profile)),
      edge_overlap = sum(keys %in% ref_edge_keys),
      attempted = move$attempted,
      eligible = move$eligible,
      accepted = move$accepted,
      accepted_same_source_domain = move$accepted_same_source_domain,
      accepted_same_target_domain = move$accepted_same_target_domain,
      accepted_both = move$accepted_both)
  }

  mode <- Sys.getenv("N3_MODE", "pilot")
  stopifnot(mode %in% c("pilot", "production"))
  factor <- as.integer(Sys.getenv("N3_FACTOR", if (mode == "pilot") "20" else "100"))
  draws <- as.integer(Sys.getenv("N3_DRAWS", if (mode == "pilot") "100" else "2500"))
  burn_factor <- as.integer(Sys.getenv("N3_BURN_FACTOR", "500"))
  chains <- as.integer(strsplit(Sys.getenv("N3_CHAINS", "1,2,3,4"), ",", fixed = TRUE)[[1]])
  stopifnot(factor > 0L, draws > 0L, burn_factor > 0L, all(chains %in% 1:4))
  attempts_per_draw <- as.integer(factor * m)
  burn_attempts <- as.integer(burn_factor * m)
  base_seed <- 20260923L
  set.seed(base_seed)
  seeds <- sample.int(.Machine$integer.max, 4L)

  cache_dir <- file.path(root, "outputs/cache/domain_mixing",
                         sprintf("%s_b%d_t%d_n%d", mode, burn_factor, factor, draws))
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  kernel_hash <- tools::md5sum(file.path(root, "R/31d_global_domainmix_kernel.cpp"))
  input_hash <- tools::md5sum(file.path(root, c("data/raw/nodes_0920.xlsx",
                                               "data/raw/edges_0920.xlsx")))

  stat_names <- c(classes, "connected", "wedges", "triangles", "mutual_dyads",
                  "node_domain_l1", "edge_overlap", "attempted", "eligible", "accepted",
                  "accepted_same_source_domain", "accepted_same_target_domain", "accepted_both")

  for (chain in chains) {
    path <- file.path(cache_dir, sprintf("N3_chain%d.rds", chain))
    if (file.exists(path)) {
      old <- readRDS(path)
      stopifnot(identical(unname(old$kernel_md5), unname(kernel_hash)),
                identical(unname(old$input_md5), unname(input_hash)),
                old$factor == factor, old$draws == draws, old$burn_factor == burn_factor,
                old$seed == seeds[chain])
      cat("Using existing ", path, "\n", sep = "")
      next
    }
    set.seed(seeds[chain])
    state <- edge0
    burn <- n3_swap_cpp(state, dom, n, burn_attempts)
    state <- burn$edges
    stats <- matrix(NA_real_, draws, length(stat_names), dimnames = list(NULL, stat_names))
    graphs <- vector("list", draws)
    t0 <- proc.time()[3]
    for (i in seq_len(draws)) {
      move <- n3_swap_cpp(state, dom, n, attempts_per_draw)
      state <- move$edges
      stats[i, ] <- audit(state, move)
      graphs[[i]] <- state
      if (i %% 50L == 0L || i == draws) {
        cat(sprintf("N3 chain %d: %d/%d, %.1fs\n", chain, i, draws, proc.time()[3] - t0))
        flush.console()
      }
    }
    result <- list(model = "N3", chain = chain, seed = seeds[chain], base_seed = base_seed,
                   factor = factor, draws = draws, burn_factor = burn_factor,
                   attempts_per_draw = attempts_per_draw, burn_attempts = burn_attempts,
                   stats = stats, graphs = graphs, node_ids = V(g)$name,
                   domains = domains, reference_mixing = ref_mix,
                   validation = paste("Every saved graph independently rebuilt and checked in R/igraph:",
                                      "simple, edge count, node in/out degrees, exact global mixing matrix,",
                                      "and connected = W - 2T."),
                   kernel_md5 = kernel_hash, input_md5 = input_hash,
                   session = sessionInfo())
    saveRDS(result, path, compress = "gzip")
    cat("SAVED ", path, "\n", sep = "")
  }
  cat("N3 requested chains complete.\n")
})
