#!/usr/bin/env Rscript
# Generic reproduction entry point for all four SpaRWalk manuscript cohorts.
# Loads reproducibility/default_params_v4.env and a cohort-specific .env file,
# then executes SpaRWalk::run_sparwalk() and SpaRWalk::export_sparwalk_outputs().
#
# Usage:
#   Rscript reproducibility/run_cohort_sparwalk.R \
#     --cohort-env reproducibility/cohorts/NP137_endometrial.env \
#     --input-rds /path/to/preprocessed_sample.rds \
#     --prior-dir /path/to/prior_db \
#     --grn-importance-dir /path/to/step1b_importance \
#     --sample-id P034_pre \
#     --out-dir /path/to/output_dir

suppressPackageStartupMessages({
  library(SpaRWalk)
})

parse_env_file <- function(path) {
  lines <- readLines(path, warn = FALSE)
  out <- list()
  for (ln in lines) {
    ln <- trimws(sub("#.*$", "", ln))
    if (!nzchar(ln) || !grepl("=", ln, fixed = TRUE)) next
    parts <- strsplit(ln, "=", fixed = TRUE)[[1]]
    key <- trimws(parts[1])
    val <- trimws(paste(parts[-1], collapse = "="))
    val <- gsub('^"|"$', "", val)
    out[[key]] <- val
  }
  out
}

parse_cli <- function(args) {
  res <- list(default_env = "reproducibility/default_params_v4.env")
  i <- 1L
  while (i <= length(args)) {
    flag <- args[i]
    if (startsWith(flag, "--") && i < length(args)) {
      key <- gsub("-", "_", sub("^--", "", flag))
      res[[key]] <- args[i + 1L]
      i <- i + 2L
    } else {
      i <- i + 1L
    }
  }
  res
}

split_csv_or_null <- function(x) {
  if (is.null(x) || !nzchar(trimws(x))) return(NULL)
  vals <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
  vals[nzchar(vals)]
}

args <- parse_cli(commandArgs(trailingOnly = TRUE))
required <- c("cohort_env", "input_rds", "prior_dir", "grn_importance_dir", "sample_id", "out_dir")
missing_args <- setdiff(required, names(args))
if (length(missing_args) > 0L) {
  stop("Missing required arguments: ", paste(paste0("--", gsub("_", "-", missing_args)), collapse = ", "))
}

cfg <- modifyList(parse_env_file(args$default_env), parse_env_file(args$cohort_env))
inp <- readRDS(args$input_rds)

prior_grn    <- file.path(args$prior_dir, "grn_union_v3.tsv")
prior_lr     <- file.path(args$prior_dir, "lr_union_v3.tsv")
bridge_nodes <- file.path(args$prior_dir, "bridge_union_v3_nodes.tsv")
bridge_edges <- file.path(args$prior_dir, "bridge_union_v3_edges.tsv")

grn_list <- build_celltype_grns(
  importance_dir = args$grn_importance_dir,
  cell_types     = colnames(inp$sc_st_decon),
  prior_grn      = prior_grn
)

res <- run_sparwalk(
  st_spatial                = inp$st_spatial,
  st_expression             = inp$st_expression,
  st_expression_scale       = cfg$SPARWALK_ST_EXP_SCALE,
  sc_avg_log                = inp$sc_avg_log,
  sc_st_decon               = inp$sc_st_decon,
  grn_list                  = grn_list,
  drug_target               = cfg$SPARWALK_DRUG_TARGET,
  perturbation_mode         = cfg$SPARWALK_PERTURBATION_MODE,
  lr_database               = prior_lr,
  bridge_nodes              = bridge_nodes,
  bridge_edges              = bridge_edges,
  affected_cell_types       = split_csv_or_null(cfg$SPARWALK_AFFECTED_CELL_TYPES),
  seed_tfs                  = split_csv_or_null(cfg$SPARWALK_SEED_TFS),
  sample_id                 = args$sample_id,
  alpha                     = as.numeric(cfg$SPARWALK_ALPHA),
  beta                      = as.numeric(cfg$SPARWALK_BETA),
  tau                       = as.numeric(cfg$SPARWALK_TAU),
  k                         = as.integer(cfg$SPARWALK_K),
  bridge_top_k_tfs          = as.integer(cfg$SPARWALK_BRIDGE_TOP_K_TFS),
  receptor_expr_min         = as.numeric(cfg$SPARWALK_RECEPTOR_EXPR_MIN),
  block_efficiency          = as.numeric(cfg$SPARWALK_BLOCK_EFFICIENCY),
  receptor_block_efficiency = as.numeric(cfg$SPARWALK_RECEPTOR_BLOCK_EFFICIENCY)
)

dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)
export_sparwalk_outputs(res, out_dir = args$out_dir)
message("Completed SpaRWalk run for ", args$sample_id, " -> ", args$out_dir)
