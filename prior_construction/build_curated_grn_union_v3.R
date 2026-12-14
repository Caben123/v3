#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(tools)
  library(utils)
})

get_script_dir_grn_v3 <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    return(normalizePath(dirname(sub("^--file=", "", file_arg[[1]])), winslash = "/", mustWork = TRUE))
  }
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

read_tsv_grn_v3 <- function(path) {
  path <- path.expand(path)
  if (!file.exists(path)) stop("GRN source not found: ", path)
  read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
}

pick_col_grn_v3 <- function(x, candidates) {
  hit <- candidates[candidates %in% colnames(x)]
  if (length(hit)) hit[[1]] else NULL
}

to_bool_grn_v3 <- function(x) {
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}

normalize_symbol_grn_v3 <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[is.na(x)] <- ""
  x
}

collapse_grn_v3 <- function(x) {
  x <- sort(unique(trimws(as.character(x))))
  paste(x[nzchar(x)], collapse = ";")
}

standardize_dorothea_grn_v3 <- function(x) {
  tf_col <- pick_col_grn_v3(x, c("source_genesymbol", "source", "tf"))
  target_col <- pick_col_grn_v3(x, c("target_genesymbol", "target", "target_gene"))
  level_col <- pick_col_grn_v3(x, c("dorothea_level", "confidence"))
  mor_col <- pick_col_grn_v3(x, c("mor", "regulation_sign"))
  if (is.null(tf_col) || is.null(target_col) || is.null(level_col)) {
    stop("DoRothEA source lacks TF, target, or confidence columns")
  }

  if (!is.null(mor_col)) {
    mor <- suppressWarnings(as.numeric(x[[mor_col]]))
  } else {
    stim_col <- pick_col_grn_v3(x, c("is_stimulation", "stimulation"))
    inhib_col <- pick_col_grn_v3(x, c("is_inhibition", "inhibition"))
    consensus_col <- pick_col_grn_v3(x, c("consensus_stimulation"))
    if (is.null(stim_col) || is.null(inhib_col)) {
      stop("DoRothEA source lacks regulation-sign columns")
    }
    stimulation <- to_bool_grn_v3(x[[stim_col]])
    inhibition <- to_bool_grn_v3(x[[inhib_col]])
    consensus <- if (is.null(consensus_col)) stimulation else to_bool_grn_v3(x[[consensus_col]])
    mor <- ifelse(
      stimulation & inhibition,
      ifelse(consensus, 1, -1),
      ifelse(stimulation, 1, ifelse(inhibition, -1, 1))
    )
  }

  confidence <- toupper(trimws(as.character(x[[level_col]])))
  weight_map <- c(A = 1.00, B = 0.85, C = 0.70)
  out <- data.frame(
    tf = normalize_symbol_grn_v3(x[[tf_col]]),
    target_gene = normalize_symbol_grn_v3(x[[target_col]]),
    mor = sign(mor),
    confidence = confidence,
    prior_weight = unname(weight_map[confidence]),
    source_db = "DoRothEA",
    stringsAsFactors = FALSE
  )
  out[confidence %in% names(weight_map), , drop = FALSE]
}

standardize_collectri_grn_v3 <- function(x) {
  tf_col <- pick_col_grn_v3(x, c("source", "tf", "source_genesymbol"))
  target_col <- pick_col_grn_v3(x, c("target", "target_gene", "target_genesymbol"))
  mor_col <- pick_col_grn_v3(x, c("mor", "regulation_sign"))
  if (is.null(tf_col) || is.null(target_col) || is.null(mor_col)) {
    stop("CollecTRI source lacks TF, target, or mor columns")
  }
  mor <- suppressWarnings(as.numeric(x[[mor_col]]))
  data.frame(
    tf = normalize_symbol_grn_v3(x[[tf_col]]),
    target_gene = normalize_symbol_grn_v3(x[[target_col]]),
    mor = sign(mor),
    confidence = "C",
    prior_weight = 0.70,
    source_db = "CollecTRI",
    stringsAsFactors = FALSE
  )
}

standardize_nichenet_gr_v3 <- function(raw, allowed_tfs, min_support = 3L) {
  if (!all(c("from", "to", "source") %in% colnames(raw))) {
    stop("NicheNet GR source must contain from, to, and source columns")
  }
  data.table::setDT(raw)
  raw <- raw[, .(
    tf = toupper(trimws(as.character(from))),
    target_gene = toupper(trimws(as.character(to))),
    evidence_source = trimws(as.character(source))
  )]
  raw <- raw[
    tf %chin% allowed_tfs & nzchar(target_gene) & tf != target_gene & nzchar(evidence_source)
  ]
  raw <- unique(raw, by = c("tf", "target_gene", "evidence_source"))
  raw[, edge_key := paste(tf, target_gene, sep = "\r")]
  supported_keys <- raw[, .(support_count = .N), by = edge_key][support_count >= min_support]
  raw <- raw[edge_key %chin% supported_keys$edge_key]
  supported <- raw[, .(
    tf = tf[[1]],
    target_gene = target_gene[[1]],
    support_count = .N,
    source_db = paste(sort(unique(evidence_source)), collapse = ";")
  ), by = edge_key]
  supported[, edge_key := NULL]
  supported[, `:=`(
    mor = 1,
    confidence = paste0("NICHENET_", min_support, "PLUS"),
    prior_weight = 0.50,
    sign_known = FALSE,
    layer = "nichenet_supplement"
  )]
  as.data.frame(supported[, .(
    tf, target_gene, mor, confidence, prior_weight, source_db,
    support_count, sign_known, layer
  )])
}

aggregate_grn_union_v3 <- function(x) {
  invalid <- !nzchar(x$tf) | !nzchar(x$target_gene) |
    !is.finite(x$mor) | x$mor == 0 | !is.finite(x$prior_weight) | x$prior_weight <= 0
  self_loop <- x$tf == x$target_gene
  x <- x[!invalid & !self_loop, , drop = FALSE]

  edge_key <- paste(x$tf, x$target_gene, sep = "\r")
  split_rows <- split(seq_len(nrow(x)), edge_key)
  conflict_rows <- lapply(split_rows, function(idx) {
    sub <- x[idx, , drop = FALSE]
    signs <- sort(unique(sub$mor))
    if (length(signs) <= 1L) return(NULL)
    data.frame(
      tf = sub$tf[[1]],
      target_gene = sub$target_gene[[1]],
      signs = paste(signs, collapse = ";"),
      source_db = collapse_grn_v3(sub$source_db),
      stringsAsFactors = FALSE
    )
  })
  conflict_rows <- Filter(Negate(is.null), conflict_rows)
  conflicts <- if (length(conflict_rows)) do.call(rbind, conflict_rows) else data.frame(
    tf = character(), target_gene = character(), signs = character(), source_db = character(),
    stringsAsFactors = FALSE
  )
  union_rows <- lapply(split_rows, function(idx) {
    sub <- x[idx, , drop = FALSE]
    best <- which.max(sub$prior_weight)
    signs <- sort(unique(sub$mor))
    data.frame(
      tf = sub$tf[[1]],
      target_gene = sub$target_gene[[1]],
      mor = sub$mor[[best]],
      confidence = sub$confidence[[best]],
      prior_weight = max(sub$prior_weight),
      source_db = collapse_grn_v3(sub$source_db),
      support_count = length(unique(sub$source_db)),
      sign_known = length(signs) == 1L,
      layer = "core",
      stringsAsFactors = FALSE
    )
  })
  union <- if (length(union_rows)) do.call(rbind, union_rows) else data.frame(
    tf = character(), target_gene = character(), mor = numeric(), confidence = character(),
    prior_weight = numeric(), source_db = character(), support_count = integer(),
    sign_known = logical(), layer = character(),
    stringsAsFactors = FALSE
  )
  union <- union[order(union$tf, union$target_gene), , drop = FALSE]
  rownames(union) <- NULL

  list(
    union = union,
    conflicts = conflicts,
    removed_invalid = sum(invalid),
    removed_self_loop = sum(self_loop & !invalid)
  )
}

build_curated_grn_union_v3 <- function(
    script_dir = get_script_dir_grn_v3(),
    dorothea_path = file.path(script_dir, "prior_db", "sources", "dorothea_human.tsv"),
    collectri_path = file.path(script_dir, "prior_db", "sources", "collectri_human.tsv"),
    nichenet_path = file.path(
      script_dir, "prior_db", "sources", "nichenet_gr_network_3260758.rds"
    ),
    nichenet_min_support = 3L,
    out_dir = file.path(script_dir, "prior_db")) {
  dorothea_path <- normalizePath(path.expand(dorothea_path), winslash = "/", mustWork = TRUE)
  collectri_path <- normalizePath(path.expand(collectri_path), winslash = "/", mustWork = TRUE)
  nichenet_path <- normalizePath(path.expand(nichenet_path), winslash = "/", mustWork = TRUE)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  dorothea_raw <- read_tsv_grn_v3(dorothea_path)
  collectri_raw <- read_tsv_grn_v3(collectri_path)
  dorothea <- standardize_dorothea_grn_v3(dorothea_raw)
  collectri <- standardize_collectri_grn_v3(collectri_raw)
  core_result <- aggregate_grn_union_v3(rbind(dorothea, collectri))
  nichenet_raw <- readRDS(nichenet_path)
  nichenet_raw_rows <- nrow(nichenet_raw)
  nichenet <- standardize_nichenet_gr_v3(
    nichenet_raw,
    allowed_tfs = unique(core_result$union$tf),
    min_support = nichenet_min_support
  )
  core_keys <- paste(core_result$union$tf, core_result$union$target_gene, sep = "\r")
  nichenet <- nichenet[
    !paste(nichenet$tf, nichenet$target_gene, sep = "\r") %in% core_keys,
    ,
    drop = FALSE
  ]
  union <- rbind(core_result$union, nichenet)
  union <- union[order(union$tf, union$target_gene), , drop = FALSE]
  rownames(union) <- NULL

  core_path <- file.path(out_dir, "grn_core_v3.tsv")
  supplement_path <- file.path(out_dir, "grn_nichenet_supplement_v3.tsv")
  union_path <- file.path(out_dir, "grn_union_v3.tsv")
  conflict_path <- file.path(out_dir, "grn_union_v3_conflicts.tsv")
  manifest_path <- file.path(out_dir, "grn_union_v3_manifest.csv")
  write.table(core_result$union, core_path, sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(nichenet, supplement_path, sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(union, union_path, sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(core_result$conflicts, conflict_path, sep = "\t", row.names = FALSE, quote = FALSE)

  manifest <- data.frame(
    source = c("DoRothEA_ABC", "CollecTRI", "NicheNet_2019", "FINAL_UNION"),
    path = c(
      dorothea_path,
      collectri_path,
      nichenet_path,
      normalizePath(union_path, winslash = "/", mustWork = TRUE)
    ),
    md5 = c(
      unname(md5sum(dorothea_path)),
      unname(md5sum(collectri_path)),
      unname(md5sum(nichenet_path)),
      unname(md5sum(union_path))
    ),
    raw_rows = c(
      nrow(dorothea_raw), nrow(collectri_raw), nichenet_raw_rows,
      nrow(dorothea) + nrow(collectri) + nichenet_raw_rows
    ),
    standardized_rows = c(nrow(dorothea), nrow(collectri), nrow(nichenet), nrow(union)),
    removed_invalid = c(NA_integer_, NA_integer_, NA_integer_, core_result$removed_invalid),
    removed_self_loop = c(NA_integer_, NA_integer_, NA_integer_, core_result$removed_self_loop),
    sign_conflict_rows = c(
      NA_integer_, NA_integer_, NA_integer_, nrow(core_result$conflicts)
    ),
    final_edges = c(NA_integer_, NA_integer_, nrow(nichenet), nrow(union)),
    build_date = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    selection_policy = c(
      "DoRothEA levels A-C; regulation sign retained as audit metadata",
      "Published CollecTRI regulons; sign retained as audit metadata; prior_weight=0.70",
      paste0(
        "NicheNet Zenodo 3260758; regulator must be a core TF; support_count >= ",
        nichenet_min_support,
        "; unsigned prior_weight=0.50; exclude core duplicates"
      ),
      "Unsigned influence union; curated core followed by lower-weight NicheNet supplement"
    ),
    stringsAsFactors = FALSE
  )
  write.csv(manifest, manifest_path, row.names = FALSE)
  message(sprintf(
    "Wrote unsigned influence GRN union: %s (%d core + %d NicheNet = %d edges; %d sign conflicts retained for audit)",
    union_path, nrow(core_result$union), nrow(nichenet), nrow(union),
    nrow(core_result$conflicts)
  ))
  invisible(list(
    core = core_result$union,
    nichenet = nichenet,
    union = union,
    conflicts = core_result$conflicts,
    manifest = manifest
  ))
}

parse_grn_build_args_v3 <- function(args) {
  out <- list(
    out_dir = "", dorothea = "", collectri = "", nichenet = "",
    nichenet_support = ""
  )
  for (arg in args) {
    if (!grepl("^--[^=]+=", arg)) stop("Arguments must use --name=value syntax: ", arg)
    key <- sub("^--([^=]+)=.*$", "\\1", arg)
    value <- sub("^--[^=]+=", "", arg)
    if (!key %in% names(out)) stop("Unknown argument: --", key)
    out[[key]] <- value
  }
  out
}

is_direct_grn_build_v3 <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(file_arg)) return(FALSE)
  grepl("(^|/)build_curated_grn_union_v3\\.R$", sub("^--file=", "", file_arg[[1]]))
}

if (is_direct_grn_build_v3()) {
  parsed <- parse_grn_build_args_v3(commandArgs(trailingOnly = TRUE))
  script_dir <- get_script_dir_grn_v3()
  build_curated_grn_union_v3(
    script_dir = script_dir,
    dorothea_path = if (nzchar(parsed$dorothea)) parsed$dorothea else
      file.path(script_dir, "prior_db", "sources", "dorothea_human.tsv"),
    collectri_path = if (nzchar(parsed$collectri)) parsed$collectri else
      file.path(script_dir, "prior_db", "sources", "collectri_human.tsv"),
    nichenet_path = if (nzchar(parsed$nichenet)) parsed$nichenet else
      file.path(script_dir, "prior_db", "sources", "nichenet_gr_network_3260758.rds"),
    nichenet_min_support = if (nzchar(parsed$nichenet_support)) {
      as.integer(parsed$nichenet_support)
    } else {
      3L
    },
    out_dir = if (nzchar(parsed$out_dir)) parsed$out_dir else file.path(script_dir, "prior_db")
  )
}
