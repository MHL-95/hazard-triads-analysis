# Build Supplementary_Data_S3.xlsx from the analysis workbooks and caches.
# Usage: Rscript R/45_supplementary_data_s3.R [output.xlsx] [--verify-submission]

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

suppressPackageStartupMessages({
  library(dplyr); library(readxl); library(openxlsx)
})

# ==============================================================================
# 1. Inputs
# ==============================================================================
tab <- function(name) file.path(CFG$out_tables, name)
args <- if (sys.nframe() == 0L) commandArgs(trailingOnly = TRUE) else character()
verify_submission <- "--verify-submission" %in% args
args <- args[args != "--verify-submission"]
if (length(args) > 1L || any(startsWith(args, "--"))) {
  stop("Usage: Rscript R/45_supplementary_data_s3.R [output.xlsx] [--verify-submission]", call. = FALSE)
}
output <- if (length(args)) args[1] else tab("Supplementary_Data_S3.xlsx")

src <- list(
  n3    = require_input(tab("domain_mixing_10000.xlsx"), "R/31e_n3_report.R"),
  ab    = require_input(tab("deg_nodedom_10000.xlsx"), "R/31c_null_AB_resolution_match.R"),
  rec   = require_input(tab("reciprocity_null_ensembles.xlsx"), "R/39b_reciprocity_report.R"),
  joint = require_input(tab("021c_joint_domains.xlsx"), "R/38_021c_joint_domain_roles.R"),
  five  = require_input(tab("021c_joint_five_models.xlsx"), "R/38b_021c_joint_five_models.R"),
  bench = require_input(tab("connected_triad_benchmark.xlsx"), "R/36_connected_triad_null_benchmark.R"),
  scc   = require_input(tab("scc_feedback_structure.xlsx"), "R/37_scc_feedback_structure.R"),
  agg   = require_input(tab("sensitivity_exclude_aggregate_nodes.xlsx"), "R/35_sensitivity_exclude_aggregate_nodes.R"),
  flood = require_input(tab("worked_example_2021_floods.xlsx"), "R/41_worked_example_2021_floods.R")
)
rd <- function(key, sheet) as.data.frame(read_excel(src[[key]], sheet))

benchmark <- read.xlsx(src$bench, "benchmark")
stopifnot(nrow(benchmark) == 4L, all(is.finite(benchmark$oe_ratio)),
          all(benchmark$oe_ratio >= 0), all(benchmark$null_mean > 0))
if (verify_submission) {
  stopifnot(identical(sprintf("%.4f", benchmark$oe_ratio),
                      c("0.9213", "0.9448", "0.9217", "0.9457")))
}


# Internal codes in the source workbooks; A_10000 / B_10000 appear in R/31c.
relabel <- function(d, col = "model") {
  code <- sub("_10000$", "", as.character(d[[col]]))
  stopifnot(all(code %in% names(NULL_ENSEMBLE_LABELS)))
  d[[col]] <- unname(NULL_ENSEMBLE_LABELS[code])
  d$internal_code <- code
  d
}
ensemble_order <- unname(NULL_ENSEMBLE_LABELS[c("A", "N3", "C", "D", "B")])

# ==============================================================================
# 2. Sheets
# ==============================================================================
sheets <- list()
readme <- list()
add <- function(name, d, source, note) {
  stopifnot(nchar(name) <= 31, !name %in% names(sheets))
  sheets[[name]] <<- d
  readme[[length(readme) + 1]] <<- data.frame(sheet = name, content = note, source = source)
}

# Table S5: all 16 classes, five ensembles, both BH families.
census <- rd("n3", "ABN3CD_summary") %>%
  relabel() %>%
  rename(class = statistic, q_bh16 = q_bh, q_bh13 = q_bh_connected13) %>%
  mutate(connected = !class %in% c("003", "012", "102"),
         model = factor(model, ensemble_order)) %>%
  arrange(model) %>% mutate(model = as.character(model))
stopifnot(nrow(census) == 80)
add("S5_census_5_nulls", census, "domain_mixing_10000.xlsx / ABN3CD_summary",
    "Triad census against five null ensembles (10,000 graphs each): null mean, SD, O/E, z, exceedances, empirical p, BH q across 16 classes (q_bh16) and across the 13 connected classes (q_bh13; NA for disconnected classes).")

# Table S4: connected triads, with the W - 2T decomposition where W and T were stored.
conn_ab <- rd("ab", "connected_10000") %>% rename(model = ensemble, oe = OE) %>% relabel()
conn_rec <- rd("rec", "Connected") %>% relabel()
draws_n3 <- rd("n3", "Draws_N3")
conn_n3 <- rd("n3", "Connected") %>% filter(model == "N3") %>% relabel() %>%
  mutate(z = (observed - null_mean) / null_sd,
         p_empirical = (1 + sum(abs(draws_n3$connected - null_mean) >= abs(observed - null_mean))) / (nrow(draws_n3) + 1),
         null_min = min(draws_n3$connected), null_max = max(draws_n3$connected),
         observed_W = conn_rec$observed_W[1], null_W_mean = mean(draws_n3$wedges),
         observed_T = conn_rec$observed_T[1], null_T_mean = mean(draws_n3$triangles))
connected <- bind_rows(
  conn_ab %>% select(model, internal_code, observed, null_mean, null_sd, oe, deficit_pct, z, p_empirical, null_min, null_max),
  conn_n3 %>% select(model, internal_code, observed, null_mean, null_sd, oe, deficit_pct, z, p_empirical, null_min, null_max,
                     observed_W, null_W_mean, observed_T, null_T_mean),
  conn_rec %>% rename(null_min = min, null_max = max) %>%
    select(model, internal_code, observed, null_mean, null_sd, oe, deficit_pct, z, p_empirical, null_min, null_max,
           observed_W, null_W_mean, observed_T, null_T_mean)
) %>% mutate(model = factor(model, ensemble_order)) %>% arrange(model) %>% mutate(model = as.character(model))
stopifnot(nrow(connected) == 5, all(connected$observed == 40729), all(connected$null_min > 40729))
add("S4_connected_5_nulls", connected,
    "deg_nodedom_10000.xlsx / connected_10000; domain_mixing_10000.xlsx / Connected, Draws_N3; reciprocity_null_ensembles.xlsx / Connected",
    "Connected triads (observed 40,729) against five ensembles. W = undirected two-link paths, T = undirected triangles; connected = W - 2T. W and T were not stored for Deg and NodeDom graphs.")
add("Note3_benchmark_1000", rd("bench", "benchmark"), "connected_triad_benchmark.xlsx / benchmark",
    "1,000-graph benchmark for the 244-node and 236-node networks. Degree-preserving is Deg; Degree + domain-mixing is NodeDom.")

# Table S6: diagnostics.
add("S6_DegMix_MCMC", rd("n3", "MCMC_diagnostics"), "domain_mixing_10000.xlsx / MCMC_diagnostics",
    "Deg+Mix: split/fold rank-normalised R-hat, bulk and raw ESS, lag-1 autocorrelation, mean and SD for each monitored statistic.")
add("S6_DegMix_constraints", rd("n3", "Constraint_checks"), "domain_mixing_10000.xlsx / Constraint_checks",
    "Deg+Mix: exact constraint checks on all 10,000 saved graphs.")
add("S6_Rec_MCMC_graph", rd("rec", "MCMC_graph"), "reciprocity_null_ensembles.xlsx / MCMC_graph",
    "Deg+Rec (C) and Deg+Mix+Rec (D): R-hat and ESS for graph-level statistics.")
add("S6_Rec_MCMC_joint", rd("rec", "MCMC_joint"), "reciprocity_null_ensembles.xlsx / MCMC_joint",
    "Deg+Rec (C) and Deg+Mix+Rec (D): R-hat and ESS for 021C joint domain cells.")
add("S6_Rec_validation", rd("rec", "Validation"), "reciprocity_null_ensembles.xlsx / Validation",
    "Deg+Rec (C) and Deg+Mix+Rec (D): constraint validation of every saved production and validation graph.")
add("S6_Rec_moves", rd("rec", "Move_attempts"), "reciprocity_null_ensembles.xlsx / Move_attempts",
    "Deg+Rec (C) and Deg+Mix+Rec (D): attempted and accepted proposals by move type, including warm-up.")

# Tables S7 and S8, Note 4: 021C joint domains.
add("S7_021C_joint_512", rd("joint", "joint_all_512"), "021c_joint_domains.xlsx / joint_all_512",
    "Observed 021C source-relay-sink domain counts for all 512 combinations, with feasibility under the observed mixing matrix.")
add("S7_021C_marginals", rd("joint", "marginals"), "021c_joint_domains.xlsx / marginals",
    "Domain shares of source, relay and sink positions among the 8,940 induced 021C chains.")
add("S8_021C_support", rd("five", "Five_model_support") %>% relabel(),
    "021c_joint_five_models.xlsx / Five_model_support",
    "Number of realised domain combinations and Jensen-Shannon composition test under five ensembles.")
add("S8_TL_relay_all", rd("five", "Five_model_TL_relay_all") %>% relabel(),
    "021c_joint_five_models.xlsx / Five_model_TL_relay_all",
    "Technological share of relay positions, all 021C chains, under five ensembles.")
add("S8_TL_relay_MH", rd("five", "Five_model_TL_relay_MH") %>% relabel(),
    "021c_joint_five_models.xlsx / Five_model_TL_relay_MH",
    "Technological share of relay positions, 021C chains containing an MH hazard, under five ensembles.")
joint5 <- rd("five", "Joint_five_models")
model_col <- intersect(c("model", "null_model", "ensemble"), names(joint5))[1]
stopifnot(!is.na(model_col))
add("S8_021C_joint_5_nulls", relabel(joint5, model_col), "021c_joint_five_models.xlsx / Joint_five_models",
    "Each of the 512 domain combinations under five ensembles: observed, null mean, SD, O/E, z, empirical p, BH q across 512 cells and, where defined, across the 288 feasible cells.")
add("S8_relay_concentration", rd("joint", "relay_concentration"), "021c_joint_domains.xlsx / relay_concentration",
    "Concentration of relay positions in a few hazards.")
add("S8_relay_nodes", rd("joint", "relay_nodes"), "021c_joint_domains.xlsx / relay_nodes",
    "Number of 021C chains in which each hazard is the relay.")
add("Note4_named_pathways", rd("joint", "representative_pathways"), "021c_joint_domains.xlsx / representative_pathways",
    "Documented 021C chains representing the most frequent domain combinations.")
add("Note4_selected_pathways", rd("joint", "selected_pathways"), "021c_joint_domains.xlsx / selected_pathways",
    "Documented links and triad class for four selected pathways.")

# Table S9.
for (s in c("core_summary", "component_census", "domain_composition", "cycle_counts",
            "cycle_length_distribution", "robustness", "mh_position")) {
  add(paste0("S9_", s), rd("scc", s), paste0("scc_feedback_structure.xlsx / ", s),
      "Strongly connected component statistics (descriptive; no null benchmark).")
}

# Note 3: aggregated nodes.
for (s in c("Triad_overview", "Triad_counts", "Overview_components")) {
  add(paste0("Note3_", s), rd("agg", s), paste0("sensitivity_exclude_aggregate_nodes.xlsx / ", s),
      "Sensitivity to excluding the eight domain-level aggregated nodes.")
}
add("Note3_021C_aggregates", rd("joint", "aggregate_sensitivity"), "021c_joint_domains.xlsx / aggregate_sensitivity",
    "021C joint domain composition with and without the aggregated nodes.")

# Table S10.
for (s in c("edges_verified", "triad_window_classes", "triad_class_counts", "all_connected_triads",
            "casualty_insurance_search")) {
  add(paste0("S10_", s), rd("flood", s), paste0("worked_example_2021_floods.xlsx / ", s),
      "Illustrative flood-related pathway: verified links, window classes and all connected triads.")
}

# ==============================================================================
# 3. Build the workbook
# ==============================================================================
readme_df <- bind_rows(
  data.frame(sheet = "Readme",
             content = paste("Supplementary Data S3. Sheet prefixes S4-S10 match Supplementary Tables S4-S10;",
                             "Note3 and Note4 match Supplementary Notes 3 and 4. Ensembles: Deg (A), Deg+Mix (N3), Deg+Rec (C),",
                             "Deg+Mix+Rec (D) and NodeDom (B); internal_code gives the letter code. Deg+Mix, Deg+Rec and",
                             "Deg+Mix+Rec are dependent MCMC draws. The smallest possible empirical p-value is 1/10,001."),
             source = "docs/null_models.md"),
  bind_rows(readme)
)
wb <- createWorkbook()
addWorksheet(wb, "Readme"); writeData(wb, "Readme", readme_df)
for (nm in names(sheets)) { addWorksheet(wb, nm); writeData(wb, nm, sheets[[nm]]) }

# 4. Open and closed connected triads (Table S4)
closed_open_decomposition <- function() {
  cls16  <- c("003","012","102","021D","021U","021C","111D","111U",
              "030T","030C","201","120D","120U","120C","210","300")
  closed <- c("030T","030C","120D","120U","120C","210","300")
  open_c <- c("021D","021U","021C","111D","111U","201")

  obs <- c(2004804, 331725, 14186, 8583, 16254, 8940, 1826, 931,
           3296, 68, 78, 369, 254, 79, 46, 5)
  names(obs) <- cls16

  census_cols <- function(m) as.matrix(m)[, cls16, drop = FALSE]

  # MCMC chains are large (they hold the saved graphs); read the census only and
  # release each chain before reading the next.
  read_chains <- function(dir, model) {
    do.call(rbind, lapply(1:4, function(i) {
      z <- readRDS(file.path(dir, sprintf("%s_chain%d.rds", model, i)))
      s <- census_cols(z$stats); rm(z); invisible(gc()); s
    }))
  }

  ens <- list(
    "Deg"         = census_cols(readRDS(file.path(CFG$out_cache, "triads_null_matrix_degrewire_10000.rds"))),
    "Deg+Mix"     = read_chains(file.path(CFG$out_cache, "domain_mixing/production_b500_t100_n2500"), "N3"),
    "Deg+Rec"     = read_chains(file.path(CFG$out_cache, "reciprocity/production_b2000000_t50000_n2500"), "C"),
    "Deg+Mix+Rec" = read_chains(file.path(CFG$out_cache, "reciprocity/production_b2000000_t100000_n2500"), "D"),
    "NodeDom"     = census_cols(readRDS(file.path(CFG$out_cache, "triads_null_matrix_domainmix_10000.rds")))
  )
  codes <- c("Deg" = "A", "Deg+Mix" = "N3", "Deg+Rec" = "C", "Deg+Mix+Rec" = "D", "NodeDom" = "B")

  split_counts <- function(m) {
    tc <- rowSums(m[, closed, drop = FALSE])
    oc <- rowSums(m[, open_c, drop = FALSE])
    list(closed = tc, open = oc, connected = tc + oc, closed_share = tc / (tc + oc))
  }
  o <- split_counts(t(obs))

  emp_p <- function(x, ob) {
    mu <- mean(x)
    (1 + sum(abs(x - mu) >= abs(ob - mu) - 1e-10)) / (length(x) + 1)
  }

  rows <- list()
  for (nm in names(ens)) {
    r <- split_counts(ens[[nm]])
    for (st in names(r)) {
      x <- r[[st]]; ob <- o[[st]]
      rows[[length(rows) + 1]] <- data.frame(
        model = nm, internal_code = codes[[nm]], statistic = st,
        observed = ob, null_mean = mean(x), null_sd = sd(x),
        oe = ob / mean(x), z = (ob - mean(x)) / sd(x),
        null_min = min(x), null_max = max(x),
        p_empirical = emp_p(x, ob), B = length(x)
      )
    }
  }
  res <- do.call(rbind, rows)
  rownames(res) <- NULL

  readme <- data.frame(
    item = c("script", "open", "closed", "closed_share", "identity",
             "replicates", "note"),
    value = c("R/45_supplementary_data_s3.R",
              "Connected triads with exactly one unlinked pair: 021D, 021U, 021C, 111D, 111U, 201",
              "Connected triads with all three pairs linked: 030T, 030C, 120D, 120U, 120C, 210, 300 (= undirected triangles T)",
              "closed / (open + closed)",
              "connected = open + closed; computed per replicate from the 16-class census",
              "10,000 per ensemble; Deg+Mix, Deg+Rec, Deg+Mix+Rec are dependent MCMC draws",
              "Under Deg+Rec and Deg+Mix+Rec, the open shortfall equals 3 x the closed excess")
  )

  wb <- createWorkbook()
  addWorksheet(wb, "Readme");        writeData(wb, "Readme", readme)
  addWorksheet(wb, "Closed_open");   writeData(wb, "Closed_open", res)
  saveWorkbook(wb, tab("closed_open_decomposition.xlsx"), overwrite = TRUE)
  res
}

# 5. Sensitivity to excluding the lowest-ESS cell (Table S8)
cache <- file.path(CFG$out_cache, "reciprocity")
observed <- readRDS(file.path(cache, "observed.rds"))
joint <- do.call(rbind, lapply(1:4, function(chain) {
  readRDS(file.path(cache, "production_b2000000_t100000_n2500",
                    sprintf("D_chain%d.rds", chain)))$joint
}))
stopifnot(nrow(joint) == 10000L, identical(colnames(joint), observed$joint_names))
excluded <- colnames(joint) == "ET->ET->TL"
stopifnot(sum(excluded) == 1L)

summarise <- function(keep) {
  obs <- observed$obsjoint[keep]
  counts <- joint[, keep, drop = FALSE]
  shares <- counts / rowSums(counts)
  reference <- colMeans(shares)
  js <- function(p) {
    mid <- (p + reference) / 2
    i <- p > 0
    j <- reference > 0
    (sum(p[i] * log(p[i] / mid[i])) +
       sum(reference[j] * log(reference[j] / mid[j]))) / 2
  }
  empirical <- function(x, null) {
    (1 + sum(abs(null - mean(null)) + 1e-10 >= abs(x - mean(null)))) / (length(null) + 1)
  }
  support <- sum(obs > 0)
  null_support <- rowSums(counts > 0)
  tl <- grepl("->TL->", colnames(counts), fixed = TRUE)
  relay <- sum(obs[tl]) / sum(obs)
  null_relay <- rowSums(shares[, tl, drop = FALSE])
  js_obs <- js(obs / sum(obs))
  data.frame(draws = nrow(counts), observed_support = support,
             null_mean_support = mean(null_support),
             support_p_two_sided = empirical(support, null_support),
             js_observed = js_obs,
             js_p_upper = (1 + sum(apply(shares, 1, js) >= js_obs)) / (nrow(counts) + 1),
             observed_TL_relay_share = relay, null_mean_TL_relay_share = mean(null_relay),
             TL_relay_p_two_sided = empirical(relay, null_relay))
}
check <- cbind(scenario = c("All cells", "Exclude ET -> ET -> TL"),
               rbind(summarise(rep(TRUE, ncol(joint))), summarise(!excluded)))

# 6. Add the remaining sheets and export Data S3.
writeData(wb, "Note3_benchmark_1000", benchmark)

all_relay <- sheets[["S8_TL_relay_all"]]
mh_relay <- sheets[["S8_TL_relay_MH"]]
relay_q <- tl_relay_q10(all_relay, mh_relay)
all_relay$q_bh_tl10 <- relay_q$all
mh_relay$q_bh_tl10 <- relay_q$mh
writeData(wb, "S8_TL_relay_all", all_relay)
writeData(wb, "S8_TL_relay_MH", mh_relay)

decomposition <- closed_open_decomposition()
addWorksheet(wb, "S4_open_closed")
writeData(wb, "S4_open_closed", decomposition)
sheet <- "S8_ET_ET_TL_sensitivity"
addWorksheet(wb, sheet)
writeData(wb, sheet, check)

relay_rows <- readme_df$sheet %in% c("S8_TL_relay_all", "S8_TL_relay_MH")
readme_df$content[relay_rows] <- paste(readme_df$content[relay_rows],
                                     "q_bh_tl10 adjusts the 10 tests in both relay sheets together.")
readme_df <- rbind(readme_df, data.frame(
  sheet = c("S4_open_closed", sheet),
  content = c("Open and closed connected triads under five ensembles.",
              "021C support, composition and TL relay share with and without ET -> ET -> TL, under Deg+Mix+Rec."),
  source = c("closed_open_decomposition.xlsx / Closed_open", "R/45_supplementary_data_s3.R")))
writeData(wb, "Readme", readme_df)
saveWorkbook(wb, output, overwrite = TRUE)
stopifnot(isTRUE(all.equal(read.xlsx(output, sheet), check)))
message("Wrote ", display_path(output))
