# ==============================================================================
# 00_config.R
# Paths, cache locations and settings used by every script.
# ==============================================================================

current_source_file <- function() {
  for (i in rev(seq_len(sys.nframe()))) {
    ofile <- sys.frame(i)$ofile
    if (!is.null(ofile)) {
      return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
    }
  }
  NULL
}

find_project_root <- function(start = getwd()) {
  cur <- normalizePath(start, winslash = "/", mustWork = FALSE)

  repeat {
    has_r_dir <- dir.exists(file.path(cur, "R"))
    has_data  <- dir.exists(file.path(cur, "data", "raw"))
    has_readme <- file.exists(file.path(cur, "README.md"))

    if (has_r_dir && has_data && has_readme) {
      return(cur)
    }

    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }

  stop("Could not locate project root. Run inside the project or source scripts from the repository checkout.")
}

source_file <- current_source_file()
root_hint <- if (is.null(source_file)) getwd() else dirname(dirname(source_file))
project_root <- find_project_root(root_hint)

display_path <- function(path) {
  path_norm <- normalizePath(path, winslash = "/", mustWork = FALSE)
  root_norm <- normalizePath(project_root, winslash = "/", mustWork = FALSE)

  if (startsWith(path_norm, root_norm)) {
    rel <- substr(path_norm, nchar(root_norm) + 1L, nchar(path_norm))
    rel <- sub("^/+", "", rel)
    if (nzchar(rel)) return(rel)
  }

  path_norm
}

CFG <- list(
  project_root = project_root,
  r_dir        = file.path(project_root, "R"),

  # inputs
  nodes_xlsx = file.path(project_root, "data", "raw", "nodes_0920.xlsx"),
  edges_xlsx = file.path(project_root, "data", "raw", "edges_0920.xlsx"),
  
  # outputs
  out_root   = file.path(project_root, "outputs"),
  out_tables = file.path(project_root, "outputs", "tables"),
  out_cache  = file.path(project_root, "outputs", "cache"),
  out_figs   = file.path(project_root, "outputs", "figures"),
  
  # tables
  out_amp_csv = file.path(project_root, "outputs", "tables", "amp_counts.csv"),
  
  # cache
  out_amp_rds = file.path(project_root, "outputs", "cache", "amp_counts.rds"),
  
  # null model settings
  n_random = 1000L,

  seed = 20250920
)

dir.create(CFG$out_root,   showWarnings = FALSE, recursive = TRUE)
dir.create(CFG$out_tables, showWarnings = FALSE, recursive = TRUE)
dir.create(CFG$out_cache,  showWarnings = FALSE, recursive = TRUE)
dir.create(CFG$out_figs,   showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(CFG$nodes_xlsx), file.exists(CFG$edges_xlsx))
set.seed(CFG$seed)
options(stringsAsFactors = FALSE)
