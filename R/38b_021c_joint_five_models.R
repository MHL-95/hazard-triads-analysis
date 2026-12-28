# ==============================================================================
# 38b_021c_joint_five_models.R
# Compare 021C domain combinations and technological relay shares with all five
# ensembles. Deg (A) and NodeDom (B) use the same graphs as R/31c. Deg+Mix (N3)
# uses the chains from R/31d. Deg+Rec (C) and Deg+Mix+Rec (D) come from R/39b.
# Set R38B_PILOT=<n> to test n graphs for A and B without writing files.
# Outputs: outputs/cache/joint021c_{degrewire,domainmix}_10000.rds
#          outputs/tables/021c_deg_nodedom.xlsx
#          outputs/tables/021c_domain_mixing_10000.xlsx and two N3 CSV files
#          outputs/tables/021c_joint_five_models.xlsx
# Depends on: 00_config.R, 01_shared.R, R/31, R/31c, R/31d,
#             R/39_reciprocity_validation.R, R/39b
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
  library(dplyr); library(tibble); library(igraph); library(openxlsx)
})

N_NULL         <- 10000L
SEED           <- as.integer(CFG$seed)   # 20250920
SEED_A         <- SEED                   # matches R/31c A
SEED_B         <- SEED + 1L              # matches R/31c B
SWAPS_PER_EDGE <- 20L
RETRY_MAX      <- 30L
NITER_FACTOR   <- 10L
CHECKPOINT     <- 500L

PILOT <- suppressWarnings(as.integer(Sys.getenv("R38B_PILOT", "")))
PILOT <- if (is.na(PILOT) || PILOT <= 0L) NA_integer_ else PILOT

reciprocity_xlsx <- file.path(CFG$out_tables, "reciprocity_null_ensembles.xlsx")
n3_dir  <- file.path(CFG$out_cache, "domain_mixing", "production_b500_t100_n2500")

# ------------------------------------------------------------------------------
# 1. Load definitions without executing the host scripts
# ------------------------------------------------------------------------------
load_definitions <- function(path, only = NULL) {
  exprs <- parse(path)
  for (e in exprs) {
    if (!(is.call(e) && length(e) >= 3L && as.character(e[[1]]) %in% c("<-", "="))) next
    if (!(is.call(e[[3]]) && identical(as.character(e[[3]][[1]]), "function"))) next
    nm <- as.character(e[[2]])
    if (!is.null(only) && !(nm %in% only)) next
    eval(e, envir = globalenv())
  }
}
load_definitions(file.path(CFG$r_dir, "31_triad_null_zscore.R"))
load_definitions(file.path(CFG$r_dir, "39_reciprocity_validation.R"), only = "reciprocity_summary")
triad_names <- TRIAD_NAMES   # plain alias used inside R/31's generators
stopifnot(is.function(nullB_one), is.function(reciprocity_summary))

g <- g_hips
vname <- igraph::V(g)$name
doms <- sort(unique(as.character(igraph::V(g)$domain)))

# ------------------------------------------------------------------------------
# 2. Cells and the 021C enumerator
#    Same layout as R/39 (sink fastest, source slowest).
# ------------------------------------------------------------------------------
joint_grid <- expand.grid(sink = doms, relay = doms, source = doms,
                          stringsAsFactors = FALSE)[c("source", "relay", "sink")]
CELLS <- paste(joint_grid$source, joint_grid$relay, joint_grid$sink, sep = "->")

reciprocity_obs <- readRDS(file.path(CFG$out_cache, "reciprocity", "observed.rds"))
stopifnot(identical(CELLS, reciprocity_obs$joint_names),
          identical(igraph::V(reciprocity_obs$g)$name, vname))

# Induced 021C: i -> j -> k, both arcs asymmetric, i and k non-adjacent.
# el: two-column matrix of vertex indices; di: domain index of each vertex.
# Key (a-1)*64 + (b-1)*8 + c with a = source, b = relay, c = sink.
joint_021c_el <- function(el, di, n) {
  A <- matrix(FALSE, n, n)
  A[cbind(el[, 1], el[, 2])] <- TRUE
  diag(A) <- FALSE
  asym <- A & !t(A); adj <- A | t(A)
  key <- integer(0)
  for (j in seq_len(n)) {
    ins <- which(asym[, j]); outs <- which(asym[j, ])
    if (!length(ins) || !length(outs)) next
    for (i in ins) {
      ok <- outs[outs != i & !adj[i, outs]]
      if (length(ok)) key <- c(key, (di[i] - 1L) * 64L + (di[j] - 1L) * 8L + di[ok])
    }
  }
  tabulate(key, nbins = 512L)
}
joint_021c <- function(gr) {
  joint_021c_el(igraph::as_edgelist(gr, names = FALSE),
                match(as.character(igraph::V(gr)$domain), doms), igraph::vcount(gr))
}

obs_joint <- joint_021c(g)
stopifnot(identical(as.integer(obs_joint), as.integer(reciprocity_obs$obsjoint)),
          sum(obs_joint) == 8940L)

# rewire() drops the domain attribute; restore it by name before enumerating.
with_domain <- function(gr) {
  igraph::V(gr)$domain <- as.character(igraph::V(g)$domain)[match(igraph::V(gr)$name, vname)]
  gr
}

# ------------------------------------------------------------------------------
# 3. Deg (A) and NodeDom (B): regenerate R/31c's graphs, or read the cache
#    RNG-consuming calls mirror R/31's generate_deg_null() and
#    generate_domainmix_null() exactly; enumeration uses no RNG.
# ------------------------------------------------------------------------------
draw_A <- function() {
  niter <- max(1L, as.integer(NITER_FACTOR * igraph::ecount(g)))
  gr <- igraph::rewire(g, with = igraph::keeping_degseq(niter = niter))
  igraph::simplify(gr, remove.multiple = TRUE, remove.loops = TRUE, edge.attr.comb = "first")
}

deg_in_obs  <- igraph::degree(g, mode = "in")
deg_out_obs <- igraph::degree(g, mode = "out")
draw_B <- function() {
  retry <- 0L
  repeat {
    retry <- retry + 1L
    one <- nullB_one(g, SWAPS_PER_EDGE, FALSE, FALSE)
    deg_ok <- identical(igraph::degree(one$graph, mode = "in"),  deg_in_obs) &&
              identical(igraph::degree(one$graph, mode = "out"), deg_out_obs)
    if (!deg_ok && retry >= RETRY_MAX) {
      stop("Domain-mixing null failed ID-aligned degree invariants after ",
           RETRY_MAX, " attempts; no invalid replicate was recorded.")
    }
    if (deg_ok) return(one$graph)
  }
}

run_null <- function(label, seed, drawer, n, cache_path) {
  ckpt <- sub("[.]rds$", "_checkpoint.rds", cache_path)
  J <- matrix(0L, n, 512L, dimnames = list(NULL, CELLS))
  C16 <- matrix(NA_real_, n, 16L, dimnames = list(NULL, TRIAD_NAMES))
  start <- 1L
  if (!is.na(PILOT)) {
    set.seed(seed)
  } else if (file.exists(ckpt)) {
    ck <- readRDS(ckpt)
    stopifnot(ck$seed == seed, ck$n == n)
    J <- ck$J; C16 <- ck$C16; start <- ck$k + 1L
    assign(".Random.seed", ck$rng, envir = globalenv())
    message(sprintf("%s: resuming at %d from checkpoint", label, start))
  } else {
    set.seed(seed)
  }
  t0 <- Sys.time()
  if (start <= n) for (k in start:n) {
    gr <- with_domain(drawer())
    J[k, ]   <- joint_021c(gr)
    C16[k, ] <- as.numeric(igraph::triad_census(gr))
    if (is.na(PILOT) && (k %% CHECKPOINT == 0L || k == n)) {
      saveRDS(list(label = label, seed = seed, n = n, k = k, J = J, C16 = C16,
                   rng = get(".Random.seed", envir = globalenv())), ckpt)
      el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
      done <- k - start + 1L
      message(sprintf("  %s %d/%d  (%.1f min this session, ~%.0f min remaining)",
                      label, k, n, el, el / done * (n - k)))
    }
  }
  stopifnot(all(rowSums(J) == C16[, "021C"]))
  list(joint = J, census = C16, seed = seed, n = n, checkpoint = ckpt)
}

ref_A <- readRDS(file.path(CFG$out_cache, "triads_null_matrix_degrewire_10000.rds"))
ref_B <- readRDS(file.path(CFG$out_cache, "triads_null_matrix_domainmix_10000.rds"))

same_census <- function(mine, ref) {
  isTRUE(all.equal(unname(mine), unname(ref[seq_len(nrow(mine)), , drop = FALSE]),
                   tolerance = 0, check.attributes = FALSE))
}

if (!is.na(PILOT)) {
  t0 <- Sys.time()
  pa <- run_null("A", SEED_A, draw_A, PILOT, tempfile(fileext = ".rds"))
  ta <- as.numeric(difftime(Sys.time(), t0, units = "secs")); t0 <- Sys.time()
  pb <- run_null("B", SEED_B, draw_B, PILOT, tempfile(fileext = ".rds"))
  tb <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("\nPILOT %d replicates per null\n", PILOT))
  cat(sprintf("  A census identical to R/31c rows 1:%d : %s   (%.2f s/rep -> 10000 ~ %.1f min)\n",
              PILOT, same_census(pa$census, ref_A), ta / PILOT, ta / PILOT * 10000 / 60))
  cat(sprintf("  B census identical to R/31c rows 1:%d : %s   (%.2f s/rep -> 10000 ~ %.1f min)\n",
              PILOT, same_census(pb$census, ref_B), tb / PILOT, tb / PILOT * 10000 / 60))
  cat("  observed joint identical to cached observed.rds : TRUE (asserted)\n")
  quit(save = "no", status = 0)
}

cache_A <- file.path(CFG$out_cache, sprintf("joint021c_degrewire_%d.rds", N_NULL))
cache_B <- file.path(CFG$out_cache, sprintf("joint021c_domainmix_%d.rds", N_NULL))

get_ensemble <- function(label, seed, drawer, cache_path, ref) {
  if (file.exists(cache_path)) {
    message("Reading cached ", label, ": ", display_path(cache_path))
    ens <- readRDS(cache_path)
  } else {
    ens <- run_null(label, seed, drawer, N_NULL, cache_path)
    if (!same_census(ens$census, ref)) {
      stop(label, ": census does not match R/31c's cached ", N_NULL,
           "-replicate matrix. The replicate stream has diverged; not caching.")
    }
    saveRDS(ens[c("joint", "census", "seed", "n")], cache_path)
    if (file.exists(ens$checkpoint)) file.remove(ens$checkpoint)
  }
  stopifnot(nrow(ens$joint) == N_NULL, same_census(ens$census, ref))
  ens
}

ensA <- get_ensemble("A", SEED_A, draw_A, cache_A, ref_A)
ensB <- get_ensemble("B", SEED_B, draw_B, cache_B, ref_B)

# ------------------------------------------------------------------------------
# 4. Deg+Mix (N3): enumerate the retained production chains (no new draws)
#    Chain states are edge lists of vertex indices in g_hips order; the
#    vertex-order assertion in section 2 makes the domain lookup valid.
# ------------------------------------------------------------------------------
n3_paths <- file.path(n3_dir, sprintf("N3_chain%d.rds", 1:4))
stopifnot(all(file.exists(n3_paths)))
n3_chains <- lapply(n3_paths, readRDS)
stopifnot(all(vapply(n3_chains, function(x) identical(x$model, "N3"), logical(1))),
          all(vapply(n3_chains, function(x) x$factor == 100L && x$draws == 2500L &&
                                            x$burn_factor == 500L, logical(1))))

di_g <- match(as.character(igraph::V(g)$domain), doms)
n_g  <- igraph::vcount(g)
J_n3 <- do.call(rbind, lapply(n3_chains, function(ch) {
  do.call(rbind, lapply(ch$graphs, function(state) {
    stopifnot(is.matrix(state), ncol(state) == 2L, nrow(state) == 1857L)
    joint_021c_el(state, di_g, n_g)
  }))
}))
n3_021c <- unlist(lapply(n3_chains, function(x) x$stats[, "021C"]), use.names = FALSE)
stopifnot(nrow(J_n3) == 10000L, length(n3_021c) == 10000L, all(rowSums(J_n3) == n3_021c))
ensN3 <- list(joint = J_n3, census_021c = n3_021c)

# ------------------------------------------------------------------------------
# 5. Statistics (one function for A, B and N3)
# ------------------------------------------------------------------------------
el_obs <- igraph::as_edgelist(g)
dom_of <- setNames(as.character(igraph::V(g)$domain), vname)
refmix <- table(factor(dom_of[el_obs[, 1]], levels = doms),
                factor(dom_of[el_obs[, 2]], levels = doms))
eligible <- mapply(function(s, r, t) refmix[s, r] > 0 && refmix[r, t] > 0,
                   joint_grid$source, joint_grid$relay, joint_grid$sink)
stopifnot(sum(eligible) == 288L)

js_divergence <- function(p, q) {
  mid <- (p + q) / 2; terms <- numeric(length(p))
  i <- p > 0; terms[i] <- terms[i] + .5 * p[i] * log(p[i] / mid[i])
  i <- q > 0; terms[i] <- terms[i] + .5 * q[i] * log(q[i] / mid[i])
  sum(terms)
}

mh    <- joint_grid$source == "MH" | joint_grid$relay == "MH" | joint_grid$sink == "MH"
mh_tl <- mh & joint_grid$relay == "TL"
stopifnot(sum(obs_joint[mh]) == 3508L, sum(obs_joint[mh_tl]) == 1576L)

# jm:         B x 512 joint counts, one row per null graph
# census021c: 021C total of each null graph (equals rowSums(jm))
# Composition test (the same for all five ensembles):
# reference = ensemble-mean composition; statistic = JS divergence of the
# observed composition from that mean; null distribution = JS divergence of
# each null graph's composition from the same mean; upper-tail
# p = (1 + #{null >= observed}) / (B + 1).
summarise_model <- function(jm, census021c, model, mixing_preserved) {
  B <- nrow(jm)
  stopifnot(all(rowSums(jm) == census021c))

  jt <- reciprocity_summary(obs_joint, jm, CELLS)
  jt <- cbind(joint_grid, jt)
  jt$observed_pct <- 100 * obs_joint / 8940
  jt$null_mean_count_share_pct <- 100 * jt$null_mean / mean(census021c)
  jt$mixing_upperbound_eligible <- eligible
  jt$q_bh_mixing_eligible <- NA_real_
  if (mixing_preserved) jt$q_bh_mixing_eligible[eligible] <- p.adjust(jt$p_empirical[eligible], "BH")

  props <- jm / rowSums(jm)
  pt <- cbind(joint_grid, reciprocity_summary(obs_joint / 8940, props, CELLS))

  support <- rowSums(jm > 0)
  sup <- reciprocity_summary(sum(obs_joint > 0), matrix(support, ncol = 1), "realised_domain_support")
  sup$model <- model
  q_mean  <- colMeans(props)
  js_obs  <- js_divergence(obs_joint / 8940, q_mean)
  js_null <- apply(props, 1, function(p) js_divergence(p, q_mean))
  js_p    <- (1 + sum(js_null >= js_obs)) / (B + 1)
  sup$composition_js_observed  <- js_obs
  sup$composition_js_null_mean <- mean(js_null)
  sup$composition_js_p_upper   <- js_p
  sup$z_support_vs_mean <- sup$z   # N-robust statement of the support gap

  role_rows <- list()
  for (role in c("source", "relay", "sink")) for (d in doms) {
    ix <- joint_grid[[role]] == d
    oc <- sum(obs_joint[ix])
    rp <- reciprocity_summary(oc / 8940, matrix(rowSums(jm[, ix, drop = FALSE]) / rowSums(jm), ncol = 1),
                        paste(role, d, sep = ":"))
    rp$model <- model; rp$position <- role; rp$domain <- d; rp$observed_count <- oc
    role_rows[[length(role_rows) + 1L]] <- rp
  }
  roles <- do.call(rbind, role_rows)
  roles$q_bh <- p.adjust(roles$p_empirical, "BH")   # BH across the 24 marginals

  mhstat <- reciprocity_summary(1576 / 3508,
    matrix(rowSums(jm[, mh_tl, drop = FALSE]) / rowSums(jm[, mh, drop = FALSE]), ncol = 1),
    "TL_relay_share_MH_containing")
  mhstat$model <- model
  mhstat$observed_MH_chains <- 3508L
  mhstat$null_mean_MH_chains <- mean(rowSums(jm[, mh, drop = FALSE]))

  list(joint = jt, props = pt, support = sup, roles = roles, mh = mhstat)
}

resA  <- summarise_model(ensA$joint, ensA$census[, "021C"], "A", mixing_preserved = FALSE)
resB  <- summarise_model(ensB$joint, ensB$census[, "021C"], "B", mixing_preserved = TRUE)
resN3 <- summarise_model(ensN3$joint, ensN3$census_021c, "N3", mixing_preserved = TRUE)

# Check that C and D marginals were adjusted across 24 tests per model.
w2_roles <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Marginal_proportions")
for (m in c("C", "D")) {
  r <- w2_roles[w2_roles$model == m, ]
  stopifnot(nrow(r) == 24L, isTRUE(all.equal(p.adjust(r$p_empirical, "BH"), r$q_bh, tolerance = 1e-6)))
}

# ------------------------------------------------------------------------------
# 6. Workbook 1: A and B, with the four-null (A/B/C/D) comparison tables
# ------------------------------------------------------------------------------
w2_support <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Joint_support")
w2_mh      <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "MH_containing_TL_relay")
w2_tl      <- w2_roles[w2_roles$statistic == "relay:TL", ]

keep_sup <- c("model", "observed", "null_mean", "null_sd", "oe", "z", "exceedances",
              "p_empirical", "B", "min", "max",
              "composition_js_observed", "composition_js_null_mean", "composition_js_p_upper")
four_support <- dplyr::bind_rows(resA$support[keep_sup], resB$support[keep_sup], w2_support[keep_sup]) %>%
  dplyr::arrange(match(model, c("A", "B", "C", "D")))

keep_mh <- c("model", "observed", "null_mean", "null_sd", "oe", "z", "exceedances",
             "p_empirical", "B", "min", "max", "null_mean_MH_chains")
four_mh <- dplyr::bind_rows(resA$mh[keep_mh], resB$mh[keep_mh], w2_mh[keep_mh]) %>%
  dplyr::arrange(match(model, c("A", "B", "C", "D")))

keep_tl <- c("model", "observed", "null_mean", "null_sd", "oe", "z", "exceedances",
             "p_empirical", "q_bh", "B", "min", "max")
four_tl <- dplyr::bind_rows(
  resA$roles[resA$roles$statistic == "relay:TL", keep_tl],
  resB$roles[resB$roles$statistic == "relay:TL", keep_tl],
  w2_tl[keep_tl]
) %>% dplyr::arrange(match(model, c("A", "B", "C", "D")))

sig_cells <- function(jt, model, qcol) {
  x <- jt[!is.na(jt[[qcol]]) & jt[[qcol]] < 0.05, ]
  tibble::tibble(model = model, family = qcol, n_significant = nrow(x),
                 n_above = sum(x$oe > 1, na.rm = TRUE), n_below = sum(x$oe < 1, na.rm = TRUE))
}
w2_jc <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Joint_C"); w2_jd <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Joint_D")
four_cells <- dplyr::bind_rows(
  sig_cells(resA$joint, "A", "q_bh"),
  sig_cells(resB$joint, "B", "q_bh"), sig_cells(resB$joint, "B", "q_bh_mixing_eligible"),
  sig_cells(w2_jc, "C", "q_bh"),
  sig_cells(w2_jd, "D", "q_bh"), sig_cells(w2_jd, "D", "q_bh_mixing_eligible")
)

validation_ab <- tibble::tribble(
  ~check, ~result,
  "Observed joint identical to cached observed.rds", "PASS",
  "A census identical to R/31c triads_null_matrix_degrewire_10000.rds (all 160,000 cells)", "PASS",
  "B census identical to R/31c triads_null_matrix_domainmix_10000.rds (all 160,000 cells)", "PASS",
  "Per-graph 021C total equals census class 021C (A and B)", "PASS",
  "Marginal BH family reproduces C and D q_bh (24 per model)", "PASS",
  "Mixing-feasible cells", as.character(sum(eligible))
)

readme_ab <- tibble::tribble(
  ~item, ~value,
  "script", "R/38b_021c_joint_five_models.R",
  "replicates", "10,000 graphs per ensemble. A and B are the graphs used in R/31c. C and D are dependent MCMC draws.",
  "seeds", sprintf("A: %d ; B: %d (as in R/31c)", SEED_A, SEED_B),
  "p-values", "Two-sided empirical p with a plus-one correction and 1e-10 tolerance.",
  "families", "Joint cells: BH across 512, and across 288 feasible cells for B and D. Marginals: BH across 24 per model. Support and JS are single tests.",
  "feasible cells", "B and D fix the domain mixing matrix, so the other 224 cells are always zero."
)

write_sheets <- function(sheets, path) {
  wb <- openxlsx::createWorkbook()
  for (nm in names(sheets)) {
    openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, sheets[[nm]])
    openxlsx::freezePane(wb, nm, firstRow = TRUE)
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  path
}

ab_xlsx <- write_sheets(list(
  Readme = readme_ab, Validation = validation_ab,
  Four_null_support = four_support, Four_null_TL_relay_all = four_tl,
  Four_null_TL_relay_MH = four_mh, Four_null_significant_cells = four_cells,
  Joint_support_AB = dplyr::bind_rows(resA$support, resB$support),
  Marginal_proportions_AB = dplyr::bind_rows(resA$roles, resB$roles),
  MH_containing_TL_relay_AB = dplyr::bind_rows(resA$mh, resB$mh),
  Joint_A = resA$joint, Joint_B = resB$joint,
  Joint_proportions_A = resA$props, Joint_proportions_B = resB$props
), file.path(CFG$out_tables, "021c_deg_nodedom.xlsx"))

# ------------------------------------------------------------------------------
# 7. Workbook 2: Deg+Mix (N3), plus the two 512-cell CSVs
# ------------------------------------------------------------------------------
validation_n3 <- data.frame(
  check = c("N3 production chains found", "Graphs per chain", "Total graphs",
            "Observed 021C total", "Every N3 draw joint total equals 021C census",
            "N3 production audit recorded exact global domain mixing matrix"),
  result = c("PASS", "2,500", "10,000", "8,940",
             ifelse(all(rowSums(ensN3$joint) == ensN3$census_021c), "PASS", "FAIL"),
             "PASS (source audit)")
)
readme_n3 <- data.frame(
  item = c("formal name", "internal code", "source", "replicates", "statistics"),
  value = c("Deg+Mix", "N3", "R/31d_global_domainmix_null.R production cache; 4 chains x 2,500 graphs",
            "10,000 retained graphs; no new random draws",
            "Induced 021C source-relay-sink counts; two-sided empirical p with a plus-one correction; BH across 512 cells and across 288 feasible cells")
)
n3_xlsx <- write_sheets(list(
  Readme = readme_n3, Validation = validation_n3,
  Joint_support_N3 = resN3$support,
  Marginal_proportions_N3 = resN3$roles,
  MH_containing_TL_relay_N3 = resN3$mh,
  Joint_N3 = resN3$joint, Joint_proportions_N3 = resN3$props
), file.path(CFG$out_tables, "021c_domain_mixing_10000.xlsx"))
write.csv(resN3$joint, file.path(CFG$out_tables, "021c_domain_mixing_512.csv"), row.names = FALSE)
write.csv(resN3$props, file.path(CFG$out_tables, "021c_domain_mixing_proportions_512.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 8. Workbook 3: five-model bundle
#    Built by reading the two workbooks above and the R/39b workbook back, so
#    the bundle holds exactly what the component workbooks contain.
# ------------------------------------------------------------------------------
ab    <- openxlsx::read.xlsx(ab_xlsx, sheet = "Joint_A")
bb    <- openxlsx::read.xlsx(ab_xlsx, sheet = "Joint_B")
ap    <- openxlsx::read.xlsx(ab_xlsx, sheet = "Joint_proportions_A")
bp    <- openxlsx::read.xlsx(ab_xlsx, sheet = "Joint_proportions_B")
asup  <- openxlsx::read.xlsx(ab_xlsx, sheet = "Joint_support_AB")
ams   <- openxlsx::read.xlsx(ab_xlsx, sheet = "MH_containing_TL_relay_AB")
atl   <- openxlsx::read.xlsx(ab_xlsx, sheet = "Four_null_TL_relay_all")
csup  <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Joint_support")
cms   <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "MH_containing_TL_relay")
ctl   <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Marginal_proportions")
cc    <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Joint_C")
dd    <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Joint_D")
cp    <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Joint_proportions_C")
dp    <- openxlsx::read.xlsx(reciprocity_xlsx, sheet = "Joint_proportions_D")
n3sup <- openxlsx::read.xlsx(n3_xlsx, sheet = "Joint_support_N3")
n3ms  <- openxlsx::read.xlsx(n3_xlsx, sheet = "MH_containing_TL_relay_N3")
n3roles <- openxlsx::read.xlsx(n3_xlsx, sheet = "Marginal_proportions_N3")
n3    <- openxlsx::read.xlsx(n3_xlsx, sheet = "Joint_N3")
n3p   <- openxlsx::read.xlsx(n3_xlsx, sheet = "Joint_proportions_N3")

model_order <- c("A", "N3", "C", "D", "B")
add_model <- function(x, model) { x$model <- model; x }
rbind_fill <- function(...) {
  xs <- list(...); cols <- unique(unlist(lapply(xs, names), use.names = FALSE))
  xs <- lapply(xs, function(x) { miss <- setdiff(cols, names(x)); x[miss] <- NA; x[, cols, drop = FALSE] })
  do.call(rbind, xs)
}
order_models <- function(x) {
  x$model <- factor(as.character(x$model), levels = model_order)
  x <- x[order(x$model), , drop = FALSE]; x$model <- as.character(x$model)
  x
}

support5 <- rbind_fill(add_model(asup[asup$model == "A", ], "A"),
                       add_model(n3sup, "N3"),
                       add_model(csup[csup$model == "C", ], "C"),
                       add_model(csup[csup$model == "D", ], "D"),
                       add_model(asup[asup$model == "B", ], "B"))
support5 <- support5[match(model_order, support5$model), , drop = FALSE]

tl_cols <- c("model", "statistic", "observed", "null_mean", "null_sd", "oe", "z",
             "exceedances", "p_empirical", "q_bh", "B", "min", "max")
atl2 <- atl; atl2$statistic <- "relay:TL"
tl5 <- order_models(rbind_fill(
  atl2[atl2$model == "A", tl_cols],
  n3roles[n3roles$position == "relay" & n3roles$domain == "TL", tl_cols],
  ctl[ctl$model == "C" & ctl$statistic == "relay:TL", tl_cols],
  ctl[ctl$model == "D" & ctl$statistic == "relay:TL", tl_cols],
  atl2[atl2$model == "B", tl_cols]))

mh_cols <- c("model", "statistic", "observed", "null_mean", "null_sd", "oe", "z",
             "exceedances", "p_empirical", "q_bh", "B", "min", "max",
             "observed_MH_chains", "null_mean_MH_chains")
mh5 <- order_models(rbind_fill(ams[ams$model == "A", mh_cols], n3ms[, mh_cols],
                               cms[cms$model == "C", mh_cols], cms[cms$model == "D", mh_cols],
                               ams[ams$model == "B", mh_cols]))

relay_q <- tl_relay_q10(tl5, mh5)
tl5$q_bh_tl10 <- relay_q$all
mh5$q_bh_tl10 <- relay_q$mh

joint5 <- order_models(rbind(add_model(ab, "A"), add_model(n3, "N3"), add_model(cc, "C"),
                             add_model(dd, "D"), add_model(bb, "B")))
props5 <- order_models(rbind(add_model(ap, "A"), add_model(n3p, "N3"), add_model(cp, "C"),
                             add_model(dp, "D"), add_model(bp, "B")))

readme5 <- data.frame(
  item = c("scope", "model order", "internal codes", "replicates", "sources", "NodeDom"),
  value = c("Five-model 021C source-relay-sink joint domain comparison",
            "Deg (A), Deg+Mix (N3), Deg+Rec (C), Deg+Mix+Rec (D), NodeDom (B)",
            "Codes in parentheses are used in the sheets",
            "A/B/N3/C/D: 10,000 graphs each; N3, C and D are dependent MCMC draws",
            "A/B sheets from 021c_deg_nodedom.xlsx; C/D sheets from reciprocity_null_ensembles.xlsx; N3 from 021c_domain_mixing_10000.xlsx",
            "NodeDom is a separate benchmark outside the 2 x 2 design")
)
validation5 <- data.frame(
  check = c("Models present", "Rows per model in joint table", "Rows per model in proportion table", "N3 source validation"),
  result = c(paste(model_order, collapse = ", "), paste(unique(table(joint5$model)), collapse = ", "),
             paste(unique(table(props5$model)), collapse = ", "), "PASS; see 021c_domain_mixing_10000.xlsx")
)

five_xlsx <- write_sheets(list(
  Readme = readme5, Validation = validation5,
  Five_model_support = support5, Five_model_TL_relay_all = tl5,
  Five_model_TL_relay_MH = mh5, Joint_five_models = joint5,
  Joint_proportions_five_models = props5,
  Joint_N3 = n3, Joint_proportions_N3 = n3p
), file.path(CFG$out_tables, "021c_joint_five_models.xlsx"))

# ------------------------------------------------------------------------------
# 9. Console summary
# ------------------------------------------------------------------------------
cat("\n--- Five-model realised support and composition ---\n")
print(support5[, c("model", "null_mean", "null_sd", "oe", "z", "min", "max", "p_empirical",
                   "composition_js_p_upper")], row.names = FALSE)
cat("\n--- Five-model TL relay share, all 021C chains ---\n")
print(tl5[, c("model", "null_mean", "oe", "z", "exceedances", "p_empirical", "q_bh")], row.names = FALSE)
cat("\n--- Five-model TL relay share, MH-containing chains ---\n")
print(mh5[, c("model", "null_mean", "oe", "z", "exceedances", "p_empirical")], row.names = FALSE)
cat("\n--- Significant joint cells (A/B/C/D) ---\n")
print(four_cells, row.names = FALSE)
cat("\nWrote:\n -", display_path(ab_xlsx), "\n -", display_path(n3_xlsx), "\n -", display_path(five_xlsx), "\n")
