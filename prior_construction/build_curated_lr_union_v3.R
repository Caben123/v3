#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(utils)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

get_script_dir_prior_v3 <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_args <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_args) > 0) {
    return(normalizePath(dirname(sub("^--file=", "", file_args[[1]])), winslash = "/", mustWork = TRUE))
  }
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

normalize_gene_prior_v3 <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("^COMPLEX:", "", x)
  x <- gsub("^HLA-", "HLA", x)
  x[is.na(x)] <- ""
  x
}

split_units_prior_v3 <- function(x) {
  if (is.null(x) || length(x) == 0 || is.na(x[[1]])) return(character(0))
  x <- gsub("^COMPLEX:", "", as.character(x[[1]]))
  x <- gsub("\\([^)]*\\)", "", x)
  out <- unlist(strsplit(x, "[|,;+/\\s_]+", perl = TRUE), use.names = FALSE)
  out <- normalize_gene_prior_v3(out)
  unique(out[nzchar(out) & !out %in% c("NA", "NAN", "NULL")])
}

collapse_units_prior_v3 <- function(x) paste(split_units_prior_v3(x), collapse = "|")

clean_display_prior_v3 <- function(x, subunits) {
  y <- normalize_gene_prior_v3(x)
  if (length(y) == 0 || is.na(y[[1]]) || !nzchar(y[[1]]) || y[[1]] %in% c("NA", "NULL")) {
    return(gsub("\\|", "_", subunits, fixed = FALSE))
  }
  gsub("[|,;+/\\s]+", "_", y[[1]], perl = TRUE)
}

pick_col_prior_v3 <- function(df, candidates) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) return(NULL)
  hit[[1]]
}

read_table_prior_v3 <- function(path) {
  p <- path.expand(path %||% "")
  if (!nzchar(p) || !file.exists(p)) return(NULL)
  if (grepl("\\.csv$", p, ignore.case = TRUE)) {
    read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    read.delim(p, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  }
}

count_sources_prior_v3 <- function(x) {
  parts <- unlist(strsplit(as.character(x %||% ""), "[,;|]", perl = TRUE), use.names = FALSE)
  parts <- trimws(parts)
  length(unique(parts[nzchar(parts)]))
}

standardize_lr_source_prior_v3 <- function(df, source_label) {
  if (is.null(df) || nrow(df) == 0) return(data.frame())
  ligand_cols <- intersect(c("LIGAND_1", "LIGAND_2", "LIGAND_3"), colnames(df))
  receptor_cols <- intersect(c("RECEPTOR_1", "RECEPTOR_2", "RECEPTOR_3", "RECEPTOR_4"), colnames(df))
  if (length(ligand_cols) == 0) {
    lc <- pick_col_prior_v3(df, c("ligand", "Ligand", "source_genesymbol", "source", "from", "genesymbol_intercell_source"))
    if (!is.null(lc)) ligand_cols <- lc
  }
  if (length(receptor_cols) == 0) {
    rc <- pick_col_prior_v3(df, c("receptor", "Receptor", "target_genesymbol", "target", "to", "genesymbol_intercell_target"))
    if (!is.null(rc)) receptor_cols <- rc
  }
  if (length(ligand_cols) == 0 || length(receptor_cols) == 0) return(data.frame())

  src_col <- pick_col_prior_v3(df, c("DATABASE", "database", "source_db", "sources", "resource", "SOURCE"))
  weight_col <- pick_col_prior_v3(df, c("weight", "score", "confidence"))
  path_col <- pick_col_prior_v3(df, c("pathway_family", "pathway_name", "pathway", "annotation_strategy"))

  rows <- vector("list", nrow(df))
  for (i in seq_len(nrow(df))) {
    lig_parts <- unique(unlist(lapply(ligand_cols, function(cc) split_units_prior_v3(df[[cc]][[i]])), use.names = FALSE))
    rec_parts <- unique(unlist(lapply(receptor_cols, function(cc) split_units_prior_v3(df[[cc]][[i]])), use.names = FALSE))
    if (length(lig_parts) == 0 || length(rec_parts) == 0) next
    src <- if (is.null(src_col)) source_label else as.character(df[[src_col]][[i]])
    if (is.na(src) || !nzchar(src)) src <- source_label
    rows[[i]] <- data.frame(
      ligand = paste(lig_parts, collapse = "_"),
      receptor = paste(rec_parts, collapse = "_"),
      ligand_subunits = paste(lig_parts, collapse = "|"),
      receptor_subunits = paste(rec_parts, collapse = "|"),
      source_db = src,
      support_count = max(1L, count_sources_prior_v3(src)),
      is_complex = length(lig_parts) > 1 || length(rec_parts) > 1,
      pathway_family = if (is.null(path_col)) "" else as.character(df[[path_col]][[i]]),
      weight = if (is.null(weight_col)) 1 else suppressWarnings(as.numeric(df[[weight_col]][[i]])),
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(out) || nrow(out) == 0) return(data.frame())
  out$weight[!is.finite(out$weight)] <- 1
  out
}

load_scdiffcom_lri_prior_v3 <- function(
    snapshot_path = Sys.getenv(
      "ST_MIRANK_SCDIFFCOM_LRI_RDA",
      unset = file.path(get_script_dir_prior_v3(), "prior_db", "scDiffCom_LRI_human_1.2.0.rda")
    ),
    allow_installed_package = TRUE) {
  snapshot_path <- path.expand(snapshot_path)
  obj <- NULL
  if (file.exists(snapshot_path)) {
    env <- new.env(parent = emptyenv())
    load(snapshot_path, envir = env)
    if (exists("LRI_human", envir = env)) obj <- get("LRI_human", envir = env)
  } else if (isTRUE(allow_installed_package) && requireNamespace("scDiffCom", quietly = TRUE)) {
    env <- new.env(parent = emptyenv())
    data("LRI_human", package = "scDiffCom", envir = env)
    if (exists("LRI_human", envir = env)) obj <- get("LRI_human", envir = env)
  }
  if (is.null(obj)) {
    stop(sprintf(
      "scDiffCom curated LRI snapshot is required: %s",
      snapshot_path
    ))
  }
  if (!is.list(obj) || !"LRI_curated" %in% names(obj) || !is.data.frame(obj$LRI_curated)) {
    stop("Invalid scDiffCom LRI_human object: expected list element LRI_curated.")
  }
  required <- c(
    "LRI", "LIGAND_1", "LIGAND_2",
    "RECEPTOR_1", "RECEPTOR_2", "RECEPTOR_3",
    "DATABASE", "SOURCE"
  )
  missing <- setdiff(required, colnames(obj$LRI_curated))
  if (length(missing) > 0) {
    stop("scDiffCom LRI_curated missing columns: ", paste(missing, collapse = ", "))
  }
  if (nrow(obj$LRI_curated) != 4785L) {
    stop(sprintf(
      "Unexpected scDiffCom LRI_curated row count: %d (expected 4785 for version 1.2.0).",
      nrow(obj$LRI_curated)
    ))
  }
  obj$LRI_curated
}

standardize_scdiffcom_curated_prior_v3 <- function(df) {
  out <- standardize_lr_source_prior_v3(df, "scDiffCom_1.2.0")
  if (nrow(out) != nrow(df)) {
    stop(sprintf(
      "scDiffCom curated standardization removed rows: raw=%d standardized=%d",
      nrow(df),
      nrow(out)
    ))
  }
  original_db <- as.character(df$DATABASE)
  original_db[is.na(original_db)] <- ""
  out$source_db <- ifelse(
    nzchar(original_db),
    paste("scDiffCom_1.2.0", original_db, sep = ";"),
    "scDiffCom_1.2.0"
  )
  out$support_count <- vapply(original_db, count_sources_prior_v3, integer(1))
  out$support_count[out$support_count < 1L] <- 1L
  out
}

apply_pathway_family_rules_prior_v3 <- function(lr, rules_path) {
  rules <- read_table_prior_v3(rules_path)
  if (is.null(rules) || nrow(rules) == 0 || nrow(lr) == 0) return(lr)
  required <- c("pathway_family", "ligand_regex", "receptor_regex", "gene_regex")
  if (!all(required %in% colnames(rules))) return(lr)
  fam <- rep("", nrow(lr))
  for (i in seq_len(nrow(rules))) {
    lig_re <- as.character(rules$ligand_regex[[i]])
    rec_re <- as.character(rules$receptor_regex[[i]])
    gene_re <- as.character(rules$gene_regex[[i]])
    lig_hit <- grepl(lig_re, lr$ligand) | grepl(gene_re, lr$ligand_subunits)
    rec_hit <- grepl(rec_re, lr$receptor) | grepl(gene_re, lr$receptor_subunits)
    hit <- lig_hit & rec_hit
    fam[hit & !nzchar(fam)] <- as.character(rules$pathway_family[[i]])
  }
  existing <- as.character(lr$pathway_family)
  existing[is.na(existing)] <- ""
  lr$pathway_family <- ifelse(nzchar(existing), existing, fam)
  lr
}

deduplicate_lr_prior_v3 <- function(lr) {
  if (is.null(lr) || nrow(lr) == 0) return(data.frame())
  lr <- lr[nzchar(lr$ligand_subunits) & nzchar(lr$receptor_subunits), , drop = FALSE]
  lr$key <- paste(lr$ligand_subunits, lr$receptor_subunits, sep = "->")
  split_idx <- split(seq_len(nrow(lr)), lr$key)
  rows <- lapply(split_idx, function(idx) {
    sub <- lr[idx, , drop = FALSE]
    src <- unique(trimws(unlist(strsplit(paste(sub$source_db, collapse = ";"), "[,;|]", perl = TRUE), use.names = FALSE)))
    src <- src[nzchar(src)]
    fam <- unique(trimws(unlist(strsplit(paste(sub$pathway_family, collapse = ";"), "[,;|]", perl = TRUE), use.names = FALSE)))
    fam <- fam[nzchar(fam)]
    data.frame(
      ligand = sub$ligand[[1]],
      receptor = sub$receptor[[1]],
      ligand_subunits = sub$ligand_subunits[[1]],
      receptor_subunits = sub$receptor_subunits[[1]],
      source_db = paste(sort(src), collapse = ";"),
      support_count = length(unique(src)),
      is_complex = any(sub$is_complex %in% TRUE),
      pathway_family = paste(sort(fam), collapse = ";"),
      weight = max(suppressWarnings(as.numeric(sub$weight)), na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$weight[!is.finite(out$weight)] <- 1
  out[order(out$ligand, out$receptor), , drop = FALSE]
}

build_curated_lr_union_v3 <- function(script_dir = get_script_dir_prior_v3(),
                                      out_dir = file.path(script_dir, "prior_db")) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  snapshot_path <- Sys.getenv(
    "ST_MIRANK_SCDIFFCOM_LRI_RDA",
    unset = file.path(out_dir, "scDiffCom_LRI_human_1.2.0.rda")
  )
  scdiff <- load_scdiffcom_lri_prior_v3(snapshot_path = snapshot_path)
  lr_union <- standardize_scdiffcom_curated_prior_v3(scdiff)
  lr_union$pathway_family[is.na(lr_union$pathway_family)] <- ""
  lr_union <- apply_pathway_family_rules_prior_v3(
    lr_union,
    file.path(out_dir, "pathway_family_rules.tsv")
  )
  axis_key <- paste(lr_union$ligand_subunits, lr_union$receptor_subunits, sep = "->")
  if (anyDuplicated(axis_key)) stop("Duplicate axes found in scDiffCom curated LRI snapshot.")

  out_path <- file.path(out_dir, "lr_union_v3.tsv")
  utils::write.table(lr_union, out_path, sep = "\t", row.names = FALSE, quote = FALSE)

  man <- data.frame(
    source = "scDiffCom_LRI_curated",
    source_package = "scDiffCom",
    source_version = "1.2.0",
    snapshot_path = normalizePath(snapshot_path, winslash = "/", mustWork = TRUE),
    snapshot_md5 = unname(tools::md5sum(snapshot_path)),
    raw_rows = nrow(scdiff),
    standardized_rows = nrow(lr_union),
    removed_rows = nrow(scdiff) - nrow(lr_union),
    unique_rows_after_union = nrow(lr_union),
    complex_rows_after_union = sum(lr_union$is_complex %in% TRUE),
    final_rows_after_union = nrow(lr_union),
    build_date = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    builder = "build_curated_lr_union_v3.R",
    stringsAsFactors = FALSE
  )
  utils::write.csv(man, file.path(out_dir, "lr_union_v3_manifest.csv"), row.names = FALSE)

  message(sprintf("Wrote LR union: %s (%d rows, %d complex)", out_path, nrow(lr_union), sum(lr_union$is_complex %in% TRUE)))
  invisible(list(lr_union = lr_union, manifest = man, path = out_path))
}

if (tolower(Sys.getenv("ST_MIRANK_BUILD_CURATED_LR_SOURCE_ONLY", unset = "false")) != "true") {
  build_curated_lr_union_v3()
}
