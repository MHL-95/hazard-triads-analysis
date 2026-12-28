# ==============================================================================
# 50_run_all.R
# Run the full pipeline from the project root: Rscript R/50_run_all.R
# The MCMC samplers R/31d and R/39 are not run here. Their saved chains are read
# from outputs/cache, and the script stops if a chain file is missing.
# Ensemble codes are explained in docs/null_models.md.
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

cat("Running full pipeline...\n")

# ------------------------------------------------------------------------------
# Ensure output directories exist
# ------------------------------------------------------------------------------
if (!dir.exists(CFG$out_tables)) dir.create(CFG$out_tables, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(CFG$out_figs))   dir.create(CFG$out_figs,   recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(CFG$out_cache))  dir.create(CFG$out_cache,  recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Run each step, record its time and stop at the first error.
# ------------------------------------------------------------------------------
.run_log <- list()

# from_root = TRUE runs the script with the project root as working directory,
# for scripts that use root-relative paths.
run_step <- function(script, label, from_root = FALSE) {
  cat(sprintf("\n--- %s  (%s)\n", label, script))
  t0 <- Sys.time()
  path <- file.path(CFG$r_dir, script)
  if (from_root) {
    old <- setwd(CFG$project_root); on.exit(setwd(old), add = TRUE)
    source(path, chdir = FALSE)
  } else {
    source(path, chdir = TRUE)
  }
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  .run_log[[length(.run_log) + 1L]] <<- data.frame(
    script = script, label = label, seconds = round(secs, 1),
    stringsAsFactors = FALSE
  )
  cat(sprintf("--- done in %.1fs\n", secs))
}

# ------------------------------------------------------------------------------
# ERL descriptive outputs (Supplementary Data S1).
run_step("11_mh_influence.R", "MH intermediaries and composite influence")

# ------------------------------------------------------------------------------
# 5. Triad significance against the null ensembles (for the SI tables)
# ------------------------------------------------------------------------------
run_step("31_triad_null_zscore.R",            "Triad null benchmarking")

# ------------------------------------------------------------------------------
# 6. Robustness and sensitivity
# ------------------------------------------------------------------------------
run_step("32_stability_edge_removal.R",       "Edge-removal robustness")
run_step("35_sensitivity_exclude_aggregate_nodes.R", "Aggregate-node sensitivity")

# ------------------------------------------------------------------------------
# 7. Connected triads, cycles and 021C domains
# ------------------------------------------------------------------------------
run_step("36_connected_triad_null_benchmark.R", "Connected-triad null benchmark")
run_step("37_scc_feedback_structure.R",         "Strong components and feedback")
run_step("38_021c_joint_domain_roles.R",        "021C joint domain composition")
run_step("41_worked_example_2021_floods.R",     "2021 floods worked example (SI Table S10)")

# ------------------------------------------------------------------------------
# 7a. Five-ensemble results from cached chains
# ------------------------------------------------------------------------------
reciprocity_dir <- file.path(CFG$out_cache, "reciprocity")
n3_dir    <- file.path(CFG$out_cache, "domain_mixing", "production_b500_t100_n2500")
# Every MCMC chain file read in step 7a: 39b reads the production and the
# independent validation chains of C and D; 31e and 38b read the N3
# production chains, and 31e also reads the three N3 pilot runs.
n3_root <- file.path(CFG$out_cache, "domain_mixing")
required_chains <- c(
  file.path(reciprocity_dir, "observed.rds"),
  file.path(reciprocity_dir, "production_b2000000_t50000_n2500",  sprintf("C_chain%d.rds", 1:4)),
  file.path(reciprocity_dir, "production_b2000000_t100000_n2500", sprintf("D_chain%d.rds", 1:4)),
  file.path(reciprocity_dir, "validation_b5000000_t100000_n250",
            c(sprintf("C_chain%d.rds", 1:4), sprintf("D_chain%d.rds", 1:4))),
  file.path(n3_dir, sprintf("N3_chain%d.rds", 1:4)),
  file.path(n3_root, rep(sprintf("pilot_b500_t%d_n100", c(20L, 100L, 500L)), each = 4),
            sprintf("N3_chain%d.rds", 1:4))
)
# Read a few bytes to confirm that each file is available.
readable <- vapply(required_chains, function(f) {
  file.exists(f) && isTRUE(tryCatch(length(readBin(f, "raw", 16L)) == 16L,
                                    error = function(e) FALSE))
}, logical(1))
if (!all(readable)) {
  stop("Step 7a needs the cached MCMC chains. Missing or unreadable:\n  ",
       paste(display_path(required_chains[!readable]), collapse = "\n  "),
       "\nRestore them from backup (SHA256SUMS.txt records the bundled files and their",
       " SHA-256), or rerun R/39_reciprocity_null_ensembles.R (C, D; see",
       " docs/null_models.md) and R/31d_global_domainmix_null.R (N3).", call. = FALSE)
}
run_step("31c_null_AB_resolution_match.R", "Deg and NodeDom at 10,000 replicates")
run_step("39b_reciprocity_report.R",       "Deg+Rec and Deg+Mix+Rec audit and report", from_root = TRUE)
run_step("31e_n3_report.R",                "Five-ensemble summary (Deg+Mix and 2 x 2 design)")
run_step("38b_021c_joint_five_models.R",   "021C joint domains, five ensembles")

# ------------------------------------------------------------------------------
# 7b. Figures and SI Tables S1-S3
#     Figures 1 and 2 are diagrams and are not drawn by the pipeline.
# ------------------------------------------------------------------------------
run_step("42_manuscript_figures.R", "Main-text Figures 3-5")
run_step("43_si_tables_s1_s3.R", "SI Tables S1-S3")
run_step("47_si_figures.R", "SI Figures S1-S4", from_root = TRUE)

# ------------------------------------------------------------------------------
# 7c. Supplementary Data S3
# ------------------------------------------------------------------------------
run_step("45_supplementary_data_s3.R", "Supplementary Data S3")

# ------------------------------------------------------------------------------
# 8. Bundle (single Excel output)
# ------------------------------------------------------------------------------
run_step("40_bundle_analysis_xlsx.R",         "Unified analysis bundle")

# Supplementary Data S1 and S2: needs analysis_bundle.xlsx above.
run_step("44_supplementary_data_s1_s2.R", "Supplementary Data S1 and S2")

# ------------------------------------------------------------------------------
# Summary
# ------------------------------------------------------------------------------
timings <- do.call(rbind, .run_log)
cat("\n\n=== Step timings ===\n")
print(timings, row.names = FALSE)
cat(sprintf("\nTotal: %.1fs across %d steps\n", sum(timings$seconds), nrow(timings)))
cat("All done. Outputs in:", display_path(CFG$out_tables), "\n")
