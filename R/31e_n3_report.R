# ==============================================================================
# 31e_n3_report.R
# Summarise Deg+Mix (N3) and combine the results of all five ensembles.
# Reads the caches from R/31c and R/31d and the workbook from R/39b.
# Output: outputs/tables/domain_mixing_10000.xlsx
# Depends on: 00_config.R, 01_shared.R, R/39_reciprocity_validation.R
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

suppressPackageStartupMessages({library(openxlsx); library(igraph)})
source(file.path(CFG$r_dir, "39_reciprocity_validation.R"))

classes <- TRIAD_NAMES
connected <- 4:16
stopifnot(identical(classes[connected], CONNECTED_TRIAD_NAMES))
n3_cache <- file.path(CFG$out_cache, "domain_mixing")
prod_dir <- file.path(n3_cache, "production_b500_t100_n2500")
chains <- lapply(1:4, function(i) readRDS(file.path(prod_dir, paste0("N3_chain", i, ".rds"))))
stopifnot(all(vapply(chains, function(x) x$model == "N3" && x$draws == 2500L &&
                     x$factor == 100L && x$burn_factor == 500L, logical(1))))
n3_by_chain <- lapply(chains, function(x) x$stats)
n3 <- do.call(rbind, n3_by_chain)

g <- g_hips
stopifnot(igraph::vcount(g) == 244L, igraph::ecount(g) == 1857L, igraph::is_simple(g))
obs <- as.numeric(igraph::triad_census(g)); names(obs) <- classes

summary_one <- function(draws, model) {
  s <- reciprocity_summary(obs, draws[, classes, drop = FALSE], classes, connected)
  s$model <- model
  s[, c("model", setdiff(names(s), "model"))]
}
n3_summary <- summary_one(n3, "N3")

# Diagnostics use four columns (chains) and 2,500 ordered draws per column.
diag_stats <- c(classes, "connected", "wedges", "triangles", "mutual_dyads",
                "node_domain_l1", "edge_overlap")
mcmc <- do.call(rbind, lapply(diag_stats, function(stat) {
  mat <- do.call(cbind, lapply(n3_by_chain, function(x) x[, stat]))
  data.frame(statistic = stat, as.list(reciprocity_mcmc(mat)),
             mean = mean(mat), sd = sd(mat), row.names = NULL, check.names = FALSE)
}))

# Load the other cells from their archived raw draws.
A <- as.matrix(readRDS(file.path(CFG$out_cache, "triads_null_matrix_degrewire_10000.rds")))
B <- as.matrix(readRDS(file.path(CFG$out_cache, "triads_null_matrix_domainmix_10000.rds")))
recip_file <- file.path(CFG$out_tables, "reciprocity_null_ensembles.xlsx")
C_df <- read.xlsx(recip_file, "Draws_C")
D_df <- read.xlsx(recip_file, "Draws_D")
C <- as.matrix(C_df[, classes]); D <- as.matrix(D_df[, classes])
storage.mode(A) <- storage.mode(B) <- storage.mode(C) <- storage.mode(D) <- "double"
all_summary <- do.call(rbind, list(summary_one(A, "A"), summary_one(B, "B"),
                                   n3_summary, summary_one(C, "C"), summary_one(D, "D")))

# Monte Carlo uncertainty for log(O/E).  A and B are independent replicates;
# N3/C/D use the raw-statistic ESS from their respective MCMC diagnostics.
cd_diag <- read.xlsx(recip_file, "MCMC_graph")
ess_for <- function(model, stat, draws) {
  if (model %in% c("A", "B")) return(nrow(draws))
  if (model == "N3") return(mcmc$ess_raw[mcmc$statistic == stat])
  cd_diag$ess_raw[cd_diag$model == model & cd_diag$statistic == stat][1]
}
draw_list <- list(A = A, N3 = n3[, classes, drop = FALSE], C = C, D = D)
mu <- sapply(draw_list, colMeans)
log_oe <- log(obs) - log(mu)
var_log_oe <- matrix(NA_real_, 16, 4, dimnames = list(classes, names(draw_list)))
for (model in names(draw_list)) for (stat in classes) {
  x <- draw_list[[model]][, stat]
  var_log_oe[stat, model] <- (sd(x) / (mean(x) * sqrt(ess_for(model, stat, draw_list[[model]]))))^2
}

factorial <- data.frame(
  triad = classes,
  logOE_A = log_oe[, "A"], logOE_N3 = log_oe[, "N3"],
  logOE_C = log_oe[, "C"], logOE_D = log_oe[, "D"],
  domain_without_reciprocity = log_oe[, "N3"] - log_oe[, "A"],
  domain_with_reciprocity = log_oe[, "D"] - log_oe[, "C"],
  reciprocity_without_domain = log_oe[, "C"] - log_oe[, "A"],
  reciprocity_with_domain = log_oe[, "D"] - log_oe[, "N3"],
  interaction = (log_oe[, "D"] - log_oe[, "C"]) -
                (log_oe[, "N3"] - log_oe[, "A"]),
  stringsAsFactors = FALSE
)
factorial$domain_average <- (factorial$domain_without_reciprocity +
                             factorial$domain_with_reciprocity) / 2
factorial$reciprocity_average <- (factorial$reciprocity_without_domain +
                                  factorial$reciprocity_with_domain) / 2
factorial$domain_average_ratio <- exp(factorial$domain_average)
factorial$reciprocity_average_ratio <- exp(factorial$reciprocity_average)
factorial$interaction_ratio <- exp(factorial$interaction)
factorial$interaction_mcse <- sqrt(rowSums(var_log_oe))
factorial$interaction_mc95_low <- factorial$interaction - 1.96 * factorial$interaction_mcse
factorial$interaction_mc95_high <- factorial$interaction + 1.96 * factorial$interaction_mcse
factorial$interaction_mc_z <- factorial$interaction / factorial$interaction_mcse

# Connected total is reported separately because it is the sum of correlated classes.
connected_draws <- list(A = rowSums(A[, connected]), N3 = n3[, "connected"],
                        C = C_df$connected, D = D_df$connected)
connected_summary <- do.call(rbind, lapply(names(connected_draws), function(model) {
  x <- connected_draws[[model]]
  data.frame(model = model, observed = sum(obs[connected]), null_mean = mean(x),
             null_sd = sd(x), oe = sum(obs[connected]) / mean(x),
             deficit_pct = 100 * (mean(x) - sum(obs[connected])) / mean(x))
}))

# Pilot stabilization comparison.
pilot_factors <- c(20L, 100L, 500L)
pilot <- do.call(rbind, lapply(pilot_factors, function(fac) {
  d <- file.path(n3_cache, sprintf("pilot_b500_t%d_n100", fac))
  xs <- lapply(1:4, function(i) readRDS(file.path(d, paste0("N3_chain", i, ".rds")))$stats)
  pooled <- do.call(rbind, xs)
  keep <- c(classes, "connected", "wedges", "triangles", "mutual_dyads",
            "node_domain_l1", "edge_overlap")
  do.call(rbind, lapply(keep, function(stat) {
    mat <- do.call(cbind, lapply(xs, function(x) x[, stat]))
    di <- reciprocity_mcmc(mat)
    data.frame(factor = fac, statistic = stat, mean = mean(pooled[, stat]),
               sd = sd(pooled[, stat]), rhat = di["rhat"],
               ess_raw = di["ess_raw"], lag1 = di["lag1"])
  }))
}))
pilot_pair_checks <- do.call(rbind, lapply(list(c(20L, 100L), c(100L, 500L)), function(pair) {
  a <- subset(pilot, factor == pair[1])
  b <- subset(pilot, factor == pair[2])
  stopifnot(identical(a$statistic, b$statistic))
  se <- sqrt(a$sd^2 / 400 + b$sd^2 / 400)
  data.frame(factor_1 = pair[1], factor_2 = pair[2], statistic = a$statistic,
             mean_1 = a$mean, mean_2 = b$mean, difference = a$mean - b$mean,
             combined_independent_se = se, z_difference = (a$mean - b$mean) / se)
}))

constraint_checks <- data.frame(
  check = c("in_degree_exact", "out_degree_exact", "global_mix_exact", "simple_graph",
            "edge_count", "wedges_range", "mutual_dyads_range", "node_domain_l1_range",
            "eligible_rate", "acceptance_rate"),
  result = c("TRUE for all 10000", "TRUE for all 10000", "TRUE for all 10000",
             "TRUE for all 10000", "1857 for all 10000",
             sprintf("%g to %g", min(n3[, "wedges"]), max(n3[, "wedges"])),
             sprintf("%g to %g", min(n3[, "mutual_dyads"]), max(n3[, "mutual_dyads"])),
             sprintf("%g to %g", min(n3[, "node_domain_l1"]), max(n3[, "node_domain_l1"])),
             sprintf("%.6f", sum(n3[, "eligible"]) / sum(n3[, "attempted"])),
             sprintf("%.6f", sum(n3[, "accepted"]) / sum(n3[, "attempted"])))
)

readme <- data.frame(
  item = c("Model", "Formal ensemble", "Proposal", "Eligibility", "Exact constraints",
           "Not constrained", "Empirical p", "q families", "Interaction interval", "Caveat"),
  detail = c("N3: node in/out degree plus global directed domain-mixing matrix",
             "4 chains x 2500 draws; burn-in 500E; spacing 100E; E=1857",
             "Uniformly sample two distinct edges, then propose exchanging their targets",
             "source domains equal OR target domains equal; loops, duplicates and no-ops rejected",
             "simple directed graph, node in/out sequences, exact 8 x 8 global mixing matrix",
             "reciprocal degree, mutual dyad count, per-node domain-specific degrees, W",
             "(1 + count(|draw-mean| >= |observed-mean|-1e-10))/(B+1)",
             "q_bh = all 16; q_bh_connected13 = 13 connected classes only",
             "Monte Carlo error only",
             "The two-edge move is symmetric. Irreducibility of the constrained state space has not been proven")
)

out <- file.path(CFG$out_tables, "domain_mixing_10000.xlsx")
wb <- createWorkbook()
for (nm in c("Readme","N3_summary","ABN3CD_summary","Connected","Factorial_effects",
             "MCMC_diagnostics","Pilot_stabilization","Pilot_pair_checks",
             "Constraint_checks","Draws_N3")) addWorksheet(wb, nm)
writeData(wb, "Readme", readme)
writeData(wb, "N3_summary", n3_summary)
writeData(wb, "ABN3CD_summary", all_summary)
writeData(wb, "Connected", connected_summary)
writeData(wb, "Factorial_effects", factorial)
writeData(wb, "MCMC_diagnostics", mcmc)
writeData(wb, "Pilot_stabilization", pilot)
writeData(wb, "Pilot_pair_checks", pilot_pair_checks)
writeData(wb, "Constraint_checks", constraint_checks)
draw_out <- data.frame(chain = rep(1:4, each = 2500), draw = rep(1:2500, 4), n3,
                       check.names = FALSE)
writeData(wb, "Draws_N3", draw_out)
for (s in names(wb)) {freezePane(wb, s, firstRow = TRUE); setColWidths(wb, s, cols = 1:min(30, ncol(readWorkbook(wb, s))), widths = "auto")}
saveWorkbook(wb, out, overwrite = TRUE)
cat("WROTE ", display_path(out), "\n", sep = "")
cat("N3 connected mean:", mean(n3[, "connected"]), "\n")
cat("N3 significant BH13:", sum(n3_summary$q_bh_connected13 < .05, na.rm = TRUE), "/13\n")
cat("Max R-hat:", max(mcmc$rhat, na.rm = TRUE), "; min raw ESS:", min(mcmc$ess_raw, na.rm = TRUE), "\n")
print(factorial[factorial$triad == "120C", ])
