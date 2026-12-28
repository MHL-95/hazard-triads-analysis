# ==============================================================================
# 31c_null_AB_resolution_match.R
# Generate or load the 10,000-graph Deg (A) and NodeDom (B) ensembles.
# The generators are the functions defined in R/31. The 1,000-graph caches are
# used as a check and are not changed.
# Outputs: outputs/cache/triads_null_matrix_{degrewire,domainmix}_10000.rds
#          outputs/tables/deg_nodedom_10000.xlsx
# Depends on: 00_config.R, 01_shared.R, R/31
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

N_NEW           <- 10000L
SEED            <- as.integer(CFG$seed)   # 20250920, same policy as everything else
SWAPS_PER_EDGE  <- 20L
RETRY_MAX       <- 30L
NITER_FACTOR    <- 10L

# ------------------------------------------------------------------------------
# Load the generators without executing R/31's analysis
# ------------------------------------------------------------------------------
local({
  exprs <- parse(file.path(CFG$r_dir, "31_triad_null_zscore.R"))
  n_fun <- 0L
  for (e in exprs) {
    if (is.call(e) && length(e) >= 3L &&
        as.character(e[[1]]) %in% c("<-", "=") &&
        is.call(e[[3]]) && identical(as.character(e[[3]][[1]]), "function")) {
      eval(e, envir = globalenv()); n_fun <- n_fun + 1L
    }
  }
  message(sprintf("Loaded %d function definitions from R/31.", n_fun))
})
# The generators in R/31 use this lowercase name.
triad_names <- TRIAD_NAMES

stopifnot(is.function(generate_deg_null), is.function(generate_domainmix_null))

g <- g_hips
disc_idx <- match(DISCONNECTED_TRIAD_NAMES, TRIAD_NAMES)

# ------------------------------------------------------------------------------
# Generate (or reload from cache if already run)
# ------------------------------------------------------------------------------
cache_A <- file.path(CFG$out_cache, sprintf("triads_null_matrix_degrewire_%d.rds", N_NEW))
cache_B <- file.path(CFG$out_cache, sprintf("triads_null_matrix_domainmix_%d.rds", N_NEW))

if (file.exists(cache_A)) {
  message("Reading cached A: ", display_path(cache_A))
  matA <- readRDS(cache_A)
} else {
  set.seed(SEED)
  t0 <- Sys.time()
  matA <- generate_deg_null(g, N_NEW, niter_factor = NITER_FACTOR)
  message(sprintf("A: %d replicates in %.1f min", N_NEW,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(matA, cache_A)
}

if (file.exists(cache_B)) {
  message("Reading cached B: ", display_path(cache_B))
  matB <- readRDS(cache_B)
} else {
  set.seed(SEED + 1L)  # distinct stream from A, same base-seed policy
  t0 <- Sys.time()
  matB <- generate_domainmix_null(g, N_NEW, swaps_per_edge = SWAPS_PER_EDGE,
                                  retry_max = RETRY_MAX)
  message(sprintf("B: %d replicates in %.1f min", N_NEW,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(matB, cache_B)
}

stopifnot(nrow(matA) == N_NEW, nrow(matB) == N_NEW,
          identical(colnames(matA), TRIAD_NAMES), identical(colnames(matB), TRIAD_NAMES))

# ------------------------------------------------------------------------------
# Check against the 1,000-graph means in Supplementary Data S2
# ------------------------------------------------------------------------------
mean_1000_Deg <- c(1999846.19,339689.56,7701.32,9992.15,17950.41,10819.07,
                  1457.00,808.84,2615.14,142.24,43.41,166.83,92.25,99.60,19.46,0.54)
mean_1000_NodeDom <- c(2001121.05,337731.57,9483.83,9494.03,17337.33,10331.43,
                  1554.13,802.32,2995.18,87.99,63.61,210.45,124.56,78.34,26.56,1.61)
names(mean_1000_Deg) <- names(mean_1000_NodeDom) <- TRIAD_NAMES

# Compare means using the combined standard error of both runs.
old_A_path <- file.path(CFG$out_cache, "triads_null_matrix_degrewire_1000.rds")
old_B_path <- file.path(CFG$out_cache, "triads_null_matrix_domainmix_1000.rds")
stopifnot(file.exists(old_A_path), file.exists(old_B_path))
old_matA <- readRDS(old_A_path)
old_matB <- readRDS(old_B_path)

mk_val <- function(mat_new, mat_old, pub, lab) {
  se_new <- apply(mat_new, 2, sd) / sqrt(nrow(mat_new))
  se_old <- apply(mat_old, 2, sd) / sqrt(nrow(mat_old))
  se_comb <- sqrt(se_new^2 + se_old^2)
  diff <- colMeans(mat_new) - pub
  tibble::tibble(
    ensemble = lab, class = TRIAD_NAMES, mean_1000 = pub,
    regenerated_10000_mean = round(colMeans(mat_new), 4),
    diff = round(diff, 4), se_combined = round(se_comb, 4),
    z_combined = round(diff / se_comb, 3),
    within_2_combined_se = abs(diff) <= 2 * se_comb
  )
}
validation <- dplyr::bind_rows(
  mk_val(matA, old_matA, mean_1000_Deg, "A"),
  mk_val(matB, old_matB, mean_1000_NodeDom, "B")
)

# ------------------------------------------------------------------------------
# Recompute summary stats at N = 10,000 for A and B
# ------------------------------------------------------------------------------
obs <- c(2004804,331725,14186,8583,16254,8940,1826,931,3296,68,78,369,254,79,46,5)
names(obs) <- TRIAD_NAMES

emp_p <- function(x, o) { mu <- mean(x); (1 + sum(abs(x - mu) >= abs(o - mu) - 1e-10)) / (length(x) + 1) }

summarize_null <- function(mat, lab) {
  p <- vapply(TRIAD_NAMES, function(k) emp_p(mat[, k], obs[k]), numeric(1))
  q16 <- p.adjust(p, "BH")
  q13 <- rep(NA_real_, 16); names(q13) <- TRIAD_NAMES
  q13[-disc_idx] <- p.adjust(p[-disc_idx], "BH")
  tibble::tibble(
    ensemble = lab, class = TRIAD_NAMES, observed = obs,
    null_mean = round(colMeans(mat), 4), null_sd = round(apply(mat, 2, sd), 4),
    OE = round(obs / colMeans(mat), 4), z = round((obs - colMeans(mat)) / apply(mat, 2, sd), 3),
    p_empirical = round(p, 6), BH16 = round(q16, 6), BH13 = round(q13, 6)
  )
}

sumA <- summarize_null(matA, "A_10000")
sumB <- summarize_null(matB, "B_10000")

conn <- function(mat, lab) {
  v <- rowSums(mat[, -disc_idx, drop = FALSE]); o <- sum(obs[-disc_idx]); mu <- mean(v)
  tibble::tibble(ensemble = lab, observed = o, null_mean = round(mu, 4), null_sd = round(sd(v), 4),
    OE = round(o / mu, 5), deficit_pct = round(100 * (mu - o) / mu, 4),
    z = round((o - mu) / sd(v), 3), p_empirical = round(emp_p(v, o), 6),
    null_min = min(v), null_max = max(v))
}
connected <- dplyr::bind_rows(conn(matA, "A_10000"), conn(matB, "B_10000"))

# ------------------------------------------------------------------------------
# Workbook
# ------------------------------------------------------------------------------
readme <- tibble::tribble(
  ~item, ~value,
  "script", "R/31c_null_AB_resolution_match.R",
  "contents", "Deg (A) and NodeDom (B), 10,000 graphs each. The generators are defined in R/31.",
  "seed", sprintf("A: %d ; B: %d ", SEED, SEED + 1L),
  "validation", "comparison_1000 compares these means with the 1,000-graph means in Supplementary Data S2."
)

wb <- createWorkbook()
sheets <- list(readme = readme, comparison_1000 = validation,
              summary_A_10000 = sumA, summary_B_10000 = sumB, connected_10000 = connected)
for (nm in names(sheets)) { addWorksheet(wb, nm); writeData(wb, nm, sheets[[nm]]); freezePane(wb, nm, firstRow = TRUE) }
out_xlsx <- file.path(CFG$out_tables, "deg_nodedom_10000.xlsx")
saveWorkbook(wb, out_xlsx, overwrite = TRUE)

cat("\n--- Comparison with the 1,000-graph means ---\n")
validation %>% dplyr::group_by(ensemble) %>%
  dplyr::summarise(max_abs_z = max(abs(z_combined)), n_over_2 = sum(abs(z_combined) > 2),
                   n_over_3 = sum(abs(z_combined) > 3)) %>%
  as.data.frame() %>% print(row.names = FALSE)
cat("(With 16 classes, one to three |z| values above 2 are expected by chance.)
")

cat("\n--- Focal classes at N=10000 ---\n")
dplyr::bind_rows(sumA, sumB) %>% dplyr::filter(class %in% c("030T","120D","120U","210","300")) %>%
  dplyr::select(ensemble, class, observed, OE, z, p_empirical, BH16, BH13) %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\n--- Connected triads at N=10000 ---\n")
print(as.data.frame(connected), row.names = FALSE)

cat("\nWrote:\n -", display_path(out_xlsx), "\n -", display_path(cache_A), "\n -", display_path(cache_B), "\n")
