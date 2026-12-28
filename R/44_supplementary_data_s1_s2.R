# ==============================================================================
# 44_supplementary_data_s1_s2.R
# Build Supplementary Data S1 (network and descriptive results) and S2 (the
# 1,000-graph ensembles and edge-omission results).
# Depends on: 00_config.R, 01_shared.R and the outputs of R/11, R/31, R/32 and R/40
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
  library(dplyr); library(readxl); library(openxlsx)
})

# ==============================================================================
# 1. Inputs
# ==============================================================================
tab <- function(name) file.path(CFG$out_tables, name)
src <- list(
  bundle = require_input(tab("analysis_bundle.xlsx"), "R/40_bundle_analysis_xlsx.R"),
  ci     = require_input(tab("MH_composite_influence_table.csv"), "R/11_mh_influence.R"),
  null   = require_input(tab("triads_null_model.xlsx"), "R/31_triad_null_zscore.R"),
  omit   = require_input(tab("stability_edge_removal.xlsx"), "R/32_stability_edge_removal.R")
)
rd <- function(key, sheet) as.data.frame(read_excel(src[[key]], sheet))

classes16 <- c("003","012","102","021D","021U","021C","111D","111U",
               "030T","030C","201","120D","120U","120C","210","300")
metrics <- c("in_degree","out_degree","page_rank","betweenness","closeness",
             "authority_score","hub_score")

# ==============================================================================
# 2. Data S1
# ==============================================================================
s1 <- list(); s1_readme <- list()
add1 <- function(name, d, note) {
  stopifnot(nchar(name) <= 31)
  s1[[name]] <<- d
  s1_readme[[length(s1_readme) + 1]] <<- data.frame(sheet = name, content = note)
}

nodes <- rd("bundle", "nodes")
lab <- nodes[, c("id", "label_en", "domain")]

add1("Nodes", nodes[, c("id", "label_en", "domain", "cluster")],
     paste("244 hazard nodes (236 individual hazards and 8 domain-level aggregated nodes) with HIPs",
           "domain and cluster."))

edges <- rd("bundle", "edges_used")
add1("Links", data.frame(source_id = edges$src, target_id = edges$dst,
                         raw_records = edges$edge_count),
     paste("1,857 unique directed links (source -> target). raw_records is the number of collapsed",
           "duplicate records (1,926 in total); all analyses use the binary graph."))

census <- rd("bundle", "triads")
stopifnot(nrow(census) == 16)
add1("Triad_census", data.frame(class = classes16, count = census$count,
                                connected = !classes16 %in% c("003","012","102")),
     "Directed triad census of the observed network (16 MAN classes; 13 connected).")

cen <- rd("bundle", "centrality")
add1("Centrality", cen[, c("id", "label_en", "domain", metrics)],
     paste("Seven centrality metrics on the unweighted directed graph (Table S2; Method S2).",
           "Closeness is computed in undirected mode."))

ci <- read.csv(src$ci, check.names = FALSE)
add1("MH_composite_influence",
     ci[order(-ci$composite_influence),
        c("id", "label_en", metrics, paste0(metrics, "_z"), "composite_influence")],
     paste("Composite influence of the 54 MH hazards: each full-network centrality metric is",
           "standardised across MH hazards and the seven z-scores are summed. Descriptive only."))

# Induced 021C chains a -> b -> c: both links asymmetric, a and c not adjacent.
A <- as.matrix(igraph::as_adjacency_matrix(g_hips, sparse = FALSE)) > 0
dom <- setNames(lab$domain, lab$id)[rownames(A)]
asym <- A & !t(A); adj <- A | t(A)
chains <- do.call(rbind, lapply(seq_len(nrow(A)), function(b) {
  a <- which(asym[, b]); c <- which(asym[b, ])
  if (!length(a) || !length(c)) return(NULL)
  g <- expand.grid(a = a, c = c)
  g <- g[g$a != g$c & !adj[cbind(g$a, g$c)], , drop = FALSE]
  if (!nrow(g)) return(NULL)
  data.frame(source = unname(dom[g$a]), middle = unname(dom[b]), sink = unname(dom[g$c]))
}))
stopifnot(nrow(chains) == 8940)
mh <- chains[chains$source == "MH" | chains$middle == "MH" | chains$sink == "MH", ]
stopifnot(nrow(mh) == 3508)
doms <- c("MH", "GH", "ET", "EN", "TL", "SO", "CH", "BI")
pos_n <- do.call(rbind, lapply(c("source", "middle", "sink"), function(p)
  data.frame(position = p, t(as.vector(table(factor(mh[[p]], doms)))))))
names(pos_n) <- c("position", doms)
pos_pct <- pos_n; pos_pct[doms] <- round(100 * pos_n[doms] / nrow(mh), 1)
stopifnot(pos_pct$MH[1] == 89.6, pos_pct$TL[2] == 44.9, pos_pct$TL[3] == 39.8)
add1("MH_021C_position_domain",
     bind_rows(mutate(pos_n, measure = "chains"), mutate(pos_pct, measure = "percent")) %>%
       relocate(measure, position),
     paste("Domain of the source, relay (middle) and sink positions in the 3,508 021C chains that",
           "contain at least one MH hazard. Descriptive; the null comparison is in Table S8."))

amp <- rd("bundle", "amp_counts") %>%
  rename(id = node, appearances = count) %>%
  left_join(lab, by = "id") %>%
  arrange(desc(appearances)) %>%
  select(id, label_en, domain, appearances)
add1("MH_origin_intermediaries", amp,
     paste("Appearances of non-MH hazards as intermediaries on representative directed shortest",
           "paths from MH hazards (one path retained per source-target pair). Descriptive only."))

# ==============================================================================
# 3. Data S2
# ==============================================================================
s2 <- list(); s2_readme <- list()
add2 <- function(name, d, note) {
  stopifnot(nchar(name) <= 31)
  s2[[name]] <<- d
  s2_readme[[length(s2_readme) + 1]] <<- data.frame(sheet = name, content = note)
}
summ_cols <- c("triad", "observed", "null_mean", "null_sd", "oe", "z_score",
               "p_empirical_2sided", "q_bh_fdr", "null_q05", "null_q50", "null_q95")
meta <- rd("null", "Meta")
meta_val <- function(item) meta$value[meta$item == item]

add2("Deg_1000_summary", rd("null", "Level1_Degree")[, summ_cols],
     paste("Observed census against the 1,000-graph degree-sequence ensemble (Deg).",
           "q is the Benjamini-Hochberg adjustment across 16 classes."))
add2("NodeDom_1000_summary", rd("null", "Level2_DomainMix")[, summ_cols],
     paste("Observed census against the 1,000-graph node-domain-profile ensemble (NodeDom)."))
add2("Deg_1000_null_matrix", rd("null", "NullMatrix_Degree"),
     "Triad census of each of the 1,000 Deg graphs (one row per graph).")
add2("NodeDom_1000_null_matrix", rd("null", "NullMatrix_DomainMix"),
     "Triad census of each of the 1,000 NodeDom graphs (one row per graph).")

om <- rd("omit", "Summary")
add2("Edge_omission_summary",
     om[, c("label", "p_remove", "n", "mean", "sd", "ci_lo", "ci_hi", "min", "max")],
     paste("Share of connected triads in the open 021 family (021D + 021U + 021C) after random",
           "removal of 10%, 20% and 30% of links, 500 iterations per level (Method S5; Figure S1).",
           "ci_lo and ci_hi bound the central 95% of iterations."))
add2("Edge_omission_iterations", rd("omit", "All_iterations"),
     "Open-021 share for every edge-omission iteration.")

settings <- data.frame(
  sheet = "Settings",
  content = sprintf("Seed %s; %s graphs per ensemble; Deg rewiring intensity %s x links; NodeDom %s swap attempts per link.",
                    meta_val("SEED"), meta_val("N_NULL"),
                    meta_val("Level1_niter_factor"), meta_val("SWAPS_PER_EDGE")))

# ==============================================================================
# 4. Write
# ==============================================================================
write_book <- function(sheets, readme, intro, file) {
  wb <- createWorkbook()
  addWorksheet(wb, "Readme")
  writeData(wb, "Readme", bind_rows(data.frame(sheet = "Readme", content = intro), bind_rows(readme)))
  for (nm in names(sheets)) { addWorksheet(wb, nm); writeData(wb, nm, sheets[[nm]]) }
  out <- tab(file)
  saveWorkbook(wb, out, overwrite = TRUE)
  cat(sub("\\.xlsx$", "", file), "written:", display_path(out), "(", length(sheets), "sheets )\n")
}

write_book(s1, s1_readme,
  paste("Supplementary Data S1. Directed hazard interaction network reconstructed from the 2025",
        "UNDRR-ISC Hazard Information Profiles, its triad census and descriptive structural outputs.",
        "Domain codes: MH meteorological and hydrological; TL technological; CH chemical; GH geohazards;",
        "EN environmental; BI biological; SO societal; ET extraterrestrial."),
  "Supplementary_Data_S1.xlsx")

write_book(s2, c(s2_readme, list(settings)),
  paste("Supplementary Data S2. 1,000-graph null ensembles (Deg and NodeDom) and random edge-omission",
        "results. The 10,000-graph results for all five ensembles are in Supplementary Data S3."),
  "Supplementary_Data_S2.xlsx")
