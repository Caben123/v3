# ==============================================================================
# SpaRWalk v4-dev core engine (derived from R/st-mirankv4_dev.R @ 764b99f)
# All mathematical definitions and default parameters (alpha=0.3, beta=0.6,
# tau=0.3, k=6) are preserved verbatim.
# ==============================================================================

# ==============================================================================
# SpaRWalk v4-dev core (derived from the ST-MIrank/SpaRWalk V3 core)
# ==============================================================================

# Package imports are declared in NAMESPACE (no top-level library() calls).

`%||%` <- function(x, y) if (is.null(x)) y else x

# ---- SpaRWalk environment variables ------------------------------------------
# Parameters are read from SPARWALK_* variables. Old ST_MIRANK_* names are still
# accepted (used only when the SPARWALK_* name is unset). SPARWALK_* values are
# then mirrored to ST_MIRANK_* so the shared V3 helper files, which still read
# the old names, see the same values.
sparwalk_env_compat_v4 <- function(verbose = TRUE) {
  env <- Sys.getenv()
  old_names <- grep("^ST_MIRANK_", names(env), value = TRUE)
  used_old <- character(0)
  for (o in old_names) {
    n <- sub("^ST_MIRANK_", "SPARWALK_", o)
    if (!nzchar(Sys.getenv(n, unset = "")) && nzchar(env[[o]])) {
      do.call(Sys.setenv, stats::setNames(list(env[[o]]), n))
      used_old <- c(used_old, o)
    }
  }
  if (verbose && length(used_old)) {
    message(">>> Old parameter names ST_MIRANK_* are deprecated; please use SPARWALK_*: ",
            paste(used_old, collapse = ", "))
  }
  env <- Sys.getenv()
  for (n in grep("^SPARWALK_", names(env), value = TRUE)) {
    do.call(Sys.setenv, stats::setNames(list(env[[n]]), sub("^SPARWALK_", "ST_MIRANK_", n)))
  }
  invisible(used_old)
}
# Note: sparwalk_env_compat_v4() is called on demand, not at package load.

pick_first_col_v3 <- function(df, candidates) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) return(NULL)
  hit[[1]]
}

confidence_to_weight_v3 <- function(x) {
  x <- toupper(trimws(as.character(x)))
  map <- c(A = 1.00, B = 0.85, C = 0.70, D = 0.55, E = 0.40)
  out <- map[x]
  out[is.na(out)] <- 0.70
  as.numeric(out)
}

to_bool_v3 <- function(x) {
  tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
}

safe_expm1_v3 <- function(x) {
  pmax(expm1(x), 0)
}

scale_expression_support_v3 <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[!is.finite(x)] <- 0
  x[x < 0] <- 0
  x / (1 + x)
}

sanitize_nonnegative_v3 <- function(x, default_value = 0) {
  x <- suppressWarnings(as.numeric(x))
  if (!is.finite(x)) x <- default_value
  max(x, 0)
}

sanitize_positive_v3 <- function(x, default_value = 1) {
  x <- suppressWarnings(as.numeric(x))
  if (!is.finite(x) || x <= 0) x <- default_value
  x
}

normalize_gene_symbol_v3 <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("^COMPLEX:", "", x)
  x[is.na(x)] <- ""
  x
}

split_lr_subunits_v3 <- function(x, split_underscore = FALSE) {
  if (is.null(x) || length(x) == 0 || is.na(x[[1]])) return(character(0))
  x <- as.character(x[[1]])
  x <- gsub("^COMPLEX:", "", x)
  pattern <- if (isTRUE(split_underscore)) "[|,;+/\\s_]+" else "[|,;+/\\s]+"
  out <- unlist(strsplit(x, pattern, perl = TRUE), use.names = FALSE)
  out <- normalize_gene_symbol_v3(out)
  unique(out[nzchar(out)])
}

collapse_lr_subunits_v3 <- function(x) {
  out <- split_lr_subunits_v3(x, split_underscore = FALSE)
  paste(out, collapse = "|")
}

clean_lr_display_v3 <- function(x, subunits = NULL) {
  x <- normalize_gene_symbol_v3(x)
  if (is.na(x) || !nzchar(x)) {
    parts <- split_lr_subunits_v3(subunits, split_underscore = FALSE)
    return(paste(parts, collapse = "_"))
  }
  gsub("[|,;+/\\s]+", "_", x, perl = TRUE)
}

axis_side_subunits_v3 <- function(axes_set, ax, side = c("ligand", "receptor")) {
  side <- match.arg(side)
  sub_col <- paste0(side, "_subunits")
  display_col <- side
  if (sub_col %in% colnames(axes_set)) {
    out <- split_lr_subunits_v3(axes_set[[sub_col]][[ax]], split_underscore = FALSE)
    if (length(out) > 0) return(out)
  }
  split_lr_subunits_v3(axes_set[[display_col]][[ax]], split_underscore = TRUE)
}

axis_side_has_gene_v3 <- function(subunit_col, gene) {
  gene <- normalize_gene_symbol_v3(gene)
  vapply(subunit_col, function(x) gene %in% split_lr_subunits_v3(x), logical(1))
}

axis_side_intersects_v3 <- function(subunit_col, genes) {
  genes <- normalize_gene_symbol_v3(genes)
  vapply(subunit_col, function(x) {
    length(intersect(split_lr_subunits_v3(x), genes)) > 0
  }, logical(1))
}

axis_side_named_stat_v3 <- function(subunit_col, named_values, stat = c("max", "min")) {
  stat <- match.arg(stat)
  vapply(subunit_col, function(x) {
    genes <- split_lr_subunits_v3(x)
    if (length(genes) == 0) return(0)
    vals <- safe_named_lookup_v3(named_values, genes, default = 0)
    vals <- vals[is.finite(vals)]
    if (length(vals) == 0) return(0)
    if (stat == "min") min(vals) else max(vals)
  }, numeric(1))
}

calc_complex_side_ct_v3 <- function(subunits,
                                    E_base_mat,
                                    fc_mat,
                                    cell_types) {
  subunits <- normalize_gene_symbol_v3(subunits)
  subunits <- subunits[nzchar(subunits)]
  if (length(subunits) == 0) return(NULL)
  if (!all(subunits %in% rownames(E_base_mat)) || !all(subunits %in% rownames(fc_mat))) {
    return(NULL)
  }

  base_sub <- as.matrix(E_base_mat[subunits, cell_types, drop = FALSE])
  fc_sub <- as.matrix(fc_mat[subunits, cell_types, drop = FALSE])
  pert_sub <- base_sub * fc_sub

  base_ct <- apply(base_sub, 2, min)
  pert_ct <- apply(pert_sub, 2, min)
  fc_ct <- rep(1, length(base_ct))
  nz <- base_ct > 0
  fc_ct[nz] <- pert_ct[nz] / base_ct[nz]
  fc_ct[!is.finite(fc_ct) | fc_ct <= 0] <- 1e-8
  names(base_ct) <- names(pert_ct) <- names(fc_ct) <- cell_types

  list(base = as.numeric(base_ct), pert = as.numeric(pert_ct), fc = as.numeric(fc_ct))
}

calc_axis_effect_metrics_v3 <- function(axes_set, E_base_mat, E_pert_mat) {
  if (!is.matrix(E_base_mat)) E_base_mat <- as.matrix(E_base_mat)
  if (!is.matrix(E_pert_mat)) E_pert_mat <- as.matrix(E_pert_mat)
  cell_types <- intersect(colnames(E_base_mat), colnames(E_pert_mat))
  safe_side_log_fc <- function(subunits) {
    genes <- split_lr_subunits_v3(subunits)
    if (!length(genes) || !all(genes %in% rownames(E_base_mat)) ||
        !all(genes %in% rownames(E_pert_mat))) return(0)
    base <- apply(E_base_mat[genes, cell_types, drop = FALSE], 2, min)
    pert <- apply(E_pert_mat[genes, cell_types, drop = FALSE], 2, min)
    out <- rep(0, length(base)); ok <- base > 0
    out[ok] <- log((pert[ok] + 1e-12) / (base[ok] + 1e-12))
    out[!is.finite(out)] <- 0
    max(abs(out), na.rm = TRUE)
  }
  ligand_subunits <- if ("ligand_subunits" %in% colnames(axes_set)) axes_set$ligand_subunits else axes_set$ligand
  receptor_subunits <- if ("receptor_subunits" %in% colnames(axes_set)) axes_set$receptor_subunits else axes_set$receptor
  ligand_effect <- vapply(ligand_subunits, safe_side_log_fc, numeric(1))
  receptor_effect <- vapply(receptor_subunits, safe_side_log_fc, numeric(1))
  data.frame(
    ligand_max_abs_log_fc = ligand_effect,
    receptor_max_abs_log_fc = receptor_effect,
    axis_max_abs_log_fc = pmax(ligand_effect, receptor_effect),
    stringsAsFactors = FALSE
  )
}

sanitize_top_k_v3 <- function(x, default_value = Inf) {
  if (is.infinite(x)) return(Inf)
  x <- suppressWarnings(as.integer(x))
  if (!is.finite(x) || is.na(x) || x < 1) return(default_value)
  as.integer(x)
}

top_k_named_weights_v3 <- function(w, k = Inf, use_abs = TRUE) {
  if (is.null(w) || length(w) == 0) return(numeric(0))
  w_names <- names(w)
  w <- as.numeric(w)
  names(w) <- w_names
  keep <- !is.na(names(w)) & nzchar(names(w)) & is.finite(w)
  w <- w[keep]
  if (length(w) == 0) return(numeric(0))
  ord_score <- if (isTRUE(use_abs)) abs(w) else w
  ord <- order(ord_score, decreasing = TRUE)
  w <- w[ord]
  if (!is.infinite(k) && length(w) > k) {
    w <- w[seq_len(k)]
  }
  w
}

read_tabular_file_v3 <- function(path) {
  if (!nzchar(path)) return(NULL)
  p <- path.expand(path)
  if (!file.exists(p)) return(NULL)
  if (grepl("\\.csv$", p, ignore.case = TRUE)) {
    return(utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE))
  }
  utils::read.delim(p, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
}

split_bridge_paths_v3 <- function(x) {
  if (length(x) == 0) return(character(0))
  x <- as.character(x)
  x <- x[nzchar(trimws(x))]
  if (length(x) == 0) return(character(0))
  parts <- unlist(strsplit(x, "[,;]", perl = TRUE), use.names = FALSE)
  parts <- trimws(parts)
  parts[nzchar(parts)]
}


# ------------------------------------------------------------------------------
# Module 1: unsigned influence GRN
# ------------------------------------------------------------------------------

load_dorothea_prior_v3 <- function(organism = "human",
                                   confidence_levels = c("A", "B", "C"),
                                   cache_candidates = NULL) {
  if (!organism %in% c("human", "mouse")) {
    stop("organism must be 'human' or 'mouse'")
  }

  fallback_candidates <- unique(c(
    cache_candidates %||% character(0),
    Sys.getenv("SPARWALK_DOROTHEA_TSV", unset = ""),
    "./dorothea_human_omnipath.tsv",
    "../dorothea_human_omnipath.tsv",
    "~/ST-MIRank/dorothea_human_omnipath.tsv"
  ))
  fallback_candidates <- Filter(nzchar, fallback_candidates)

  read_dorothea_cache_v3 <- function(cache_file) {
    raw_net <- utils::read.delim(
      cache_file,
      sep = "\t",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

    required_cols <- c(
      "source_genesymbol", "target_genesymbol",
      "dorothea_level", "is_stimulation", "is_inhibition",
      "consensus_stimulation"
    )
    miss <- setdiff(required_cols, colnames(raw_net))
    if (length(miss) > 0) {
      stop("Local DoRothEA cache is missing columns: ", paste(miss, collapse = ", "))
    }

    is_stim <- to_bool_v3(raw_net$is_stimulation)
    is_inhib <- to_bool_v3(raw_net$is_inhibition)
    cons_stim <- to_bool_v3(raw_net$consensus_stimulation)

    mor <- ifelse(
      is_stim & is_inhib,
      ifelse(cons_stim, 1, -1),
      ifelse(is_stim, 1, ifelse(is_inhib, -1, 1))
    )

    data.frame(
      source = raw_net$source_genesymbol,
      target = raw_net$target_genesymbol,
      mor = mor,
      confidence = raw_net$dorothea_level,
      stringsAsFactors = FALSE
    )
  }

  find_dorothea_cache_v3 <- function() {
    for (p in fallback_candidates) {
      p2 <- path.expand(p)
      if (file.exists(p2)) {
        return(p2)
      }
    }
    NULL
  }

  prefer_cache <- tolower(trimws(Sys.getenv("SPARWALK_DOROTHEA_PREFER_CACHE", unset = "true"))) == "true"
  if (isTRUE(prefer_cache) && organism == "human") {
    cache_file <- find_dorothea_cache_v3()
    if (!is.null(cache_file)) {
      message(sprintf(">>> using local DoRothEA cache: %s", cache_file))
      dorothea_net <- read_dorothea_cache_v3(cache_file)
    } else {
      warning("SPARWALK_DOROTHEA_PREFER_CACHE=true but no local DoRothEA cache file was found; falling back to decoupleR.")
      dorothea_net <- NULL
    }
  } else {
    dorothea_net <- NULL
  }

  if (is.null(dorothea_net)) {
  dorothea_net <- tryCatch(
    {
      decoupleR::get_dorothea(organism = organism, levels = confidence_levels)
    },
    error = function(e) {
      if (organism != "human") {
        stop(paste0(
          "Failed to fetch DoRothEA online for non-human organism.\n",
          "Original error: ", e$message
        ))
      }

      cache_file <- find_dorothea_cache_v3()
      if (is.null(cache_file)) {
        stop(paste0(
          "DoRothEA fetch failed and no local cache file found.\n",
          "Please set SPARWALK_DOROTHEA_TSV.\n",
          "Original error: ", e$message
        ))
      }

      read_dorothea_cache_v3(cache_file)
    }
  )
  }

  source_col <- pick_first_col_v3(dorothea_net, c("source", "tf", "source_genesymbol"))
  target_col <- pick_first_col_v3(dorothea_net, c("target", "target_gene", "target_genesymbol"))
  mor_col <- pick_first_col_v3(dorothea_net, c("mor", "regulation_sign"))
  conf_col <- pick_first_col_v3(dorothea_net, c("confidence", "dorothea_level"))

  if (is.null(source_col) || is.null(target_col)) {
    stop("DoRothEA prior must contain source/target columns.")
  }
  if (is.null(mor_col)) {
    dorothea_net$mor <- 1
    mor_col <- "mor"
  }
  if (is.null(conf_col)) {
    dorothea_net$confidence <- "C"
    conf_col <- "confidence"
  }

  prior <- data.frame(
    tf = as.character(dorothea_net[[source_col]]),
    target_gene = as.character(dorothea_net[[target_col]]),
    mor = as.numeric(dorothea_net[[mor_col]]),
    confidence = as.character(dorothea_net[[conf_col]]),
    stringsAsFactors = FALSE
  )

  prior <- prior %>%
    dplyr::filter(!is.na(tf), !is.na(target_gene), nzchar(tf), nzchar(target_gene))
  prior$mor[is.na(prior$mor)] <- 1
  prior$mor[prior$mor == 0] <- 1
  prior <- prior %>%
    dplyr::filter(toupper(confidence) %in% toupper(confidence_levels))

  prior
}

load_grn_prior_v3 <- function(grn_path = Sys.getenv("SPARWALK_GRN_DB", unset = ""),
                              organism = "human",
                              confidence_levels = c("A", "B", "C")) {
  candidates <- unique(Filter(nzchar, c(
    grn_path,
    "./prior_db/grn_union_v3.tsv",
    "../prior_db/grn_union_v3.tsv",
    "~/ST-MIRank/v3/v3.0/prior_db/grn_union_v3.tsv"
  )))
  prior_path <- NULL
  for (candidate in candidates) {
    expanded <- path.expand(candidate)
    if (file.exists(expanded)) {
      prior_path <- expanded
      break
    }
  }

  if (is.null(prior_path)) {
    prior <- load_dorothea_prior_v3(
      organism = organism,
      confidence_levels = confidence_levels
    )
    prior$prior_weight <- confidence_to_weight_v3(prior$confidence)
    prior$source_db <- "DoRothEA"
    prior$support_count <- 1L
    prior$sign_known <- TRUE
    prior$layer <- "core"
    attr(prior, "grn_prior_path") <- "DoRothEA_runtime"
    return(prior)
  }

  raw <- utils::read.delim(
    prior_path,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  tf_col <- pick_first_col_v3(raw, c("tf", "source", "source_genesymbol"))
  target_col <- pick_first_col_v3(raw, c("target_gene", "target", "target_genesymbol"))
  mor_col <- pick_first_col_v3(raw, c("mor", "sign", "regulation_sign"))
  confidence_col <- pick_first_col_v3(raw, c("confidence", "dorothea_level"))
  weight_col <- pick_first_col_v3(raw, c("prior_weight", "weight"))
  source_col <- pick_first_col_v3(raw, c("source_db", "database"))
  support_col <- pick_first_col_v3(raw, c("support_count"))
  sign_known_col <- pick_first_col_v3(raw, c("sign_known"))
  layer_col <- pick_first_col_v3(raw, c("layer"))
  if (is.null(tf_col) || is.null(target_col) || is.null(mor_col)) {
    stop("GRN prior must contain TF, target, and regulation-sign columns: ", prior_path)
  }

  confidence <- if (is.null(confidence_col)) rep("C", nrow(raw)) else as.character(raw[[confidence_col]])
  prior_weight <- if (is.null(weight_col)) {
    confidence_to_weight_v3(confidence)
  } else {
    suppressWarnings(as.numeric(raw[[weight_col]]))
  }
  source_db <- if (is.null(source_col)) rep("custom_GRN", nrow(raw)) else as.character(raw[[source_col]])
  support_count <- if (is.null(support_col)) rep(1L, nrow(raw)) else suppressWarnings(as.integer(raw[[support_col]]))
  sign_known <- if (is.null(sign_known_col)) rep(TRUE, nrow(raw)) else as.logical(raw[[sign_known_col]])
  layer <- if (is.null(layer_col)) rep("core", nrow(raw)) else as.character(raw[[layer_col]])

  prior <- data.frame(
    tf = as.character(raw[[tf_col]]),
    target_gene = as.character(raw[[target_col]]),
    mor = suppressWarnings(as.numeric(raw[[mor_col]])),
    confidence = confidence,
    prior_weight = prior_weight,
    source_db = source_db,
    support_count = support_count,
    sign_known = sign_known,
    layer = layer,
    stringsAsFactors = FALSE
  )
  prior <- prior %>%
    dplyr::filter(
      !is.na(tf), !is.na(target_gene), nzchar(tf), nzchar(target_gene),
      is.finite(mor), mor != 0,
      is.finite(prior_weight), prior_weight > 0
    )
  prior$mor <- sign(prior$mor)
  prior$support_count[is.na(prior$support_count) | prior$support_count < 1L] <- 1L
  prior$sign_known[is.na(prior$sign_known)] <- FALSE
  prior$layer[is.na(prior$layer) | !nzchar(prior$layer)] <- "custom"
  attr(prior, "grn_prior_path") <- normalizePath(prior_path, winslash = "/", mustWork = TRUE)
  prior
}


# W_ij means regulator j -> target i. Regulation signs remain available in
# the prior table for audit but do not enter the influence calculation.
# Rows are target genes; columns are regulators.
build_specific_grn_v3 <- function(expr_mat,
                                  organism = "human",
                                  confidence_levels = c("A", "B", "C"),
                                  min_cells = 10,
                                  prior_net = NULL) {
  message(">>> Module 1(v3): building unsigned influence GRN")

  if (!inherits(expr_mat, "Matrix") && !is.matrix(expr_mat)) {
    expr_mat <- as.matrix(expr_mat)
  }
  if (is.null(rownames(expr_mat))) {
    stop("expr_mat must have rownames (gene symbols).")
  }
  if (ncol(expr_mat) < min_cells) {
    warning("Cell number is small (", ncol(expr_mat), "); correlations may be unstable.")
  }

  prior <- prior_net
  if (is.null(prior)) {
    prior <- load_dorothea_prior_v3(
      organism = organism,
      confidence_levels = confidence_levels
    )
  }

  expr_genes <- rownames(expr_mat)
  prior_genes <- unique(c(prior$tf, prior$target_gene))
  valid_genes <- sort(intersect(expr_genes, prior_genes))
  if (length(valid_genes) < 30) {
    stop("Too few overlapping genes between expression and prior.")
  }

  prior_f <- prior %>%
    dplyr::filter(tf %in% valid_genes, target_gene %in% valid_genes)
  if (nrow(prior_f) == 0) {
    stop("No usable TF-target edges after overlap filtering.")
  }

  expr_subset <- expr_mat[valid_genes, , drop = FALSE]
  n_genes <- length(valid_genes)
  message("    genes=", n_genes, ", cells=", ncol(expr_subset), ", prior_edges=", nrow(prior_f))

  if (n_genes < 2000) {
    if (inherits(expr_subset, "sparseMatrix")) {
      expr_subset <- as.matrix(expr_subset)
    }
    cor_mat <- suppressWarnings(stats::cor(
      t(expr_subset),
      method = "spearman",
      use = "pairwise.complete.obs"
    ))
    cor_mat[is.na(cor_mat)] <- 0
    cor_abs <- mapply(
      function(tf, target) abs(cor_mat[target, tf]),
      prior_f$tf,
      prior_f$target_gene
    )
  } else {
    # Rank-transform once, then evaluate all requested TF-target pairs by
    # matrix products. This is numerically equivalent to pairwise Spearman
    # correlations but avoids repeatedly ranking the same genes.
    expr_dense <- as.matrix(expr_subset)
    ranked <- t(apply(expr_dense, 1L, rank, ties.method = "average"))
    ranked <- ranked - rowMeans(ranked)
    norms <- sqrt(rowSums(ranked * ranked))
    norms[norms == 0 | !is.finite(norms)] <- 1
    tf_idx <- match(prior_f$tf, rownames(ranked))
    target_idx <- match(prior_f$target_gene, rownames(ranked))
    cor_abs <- rowSums(ranked[tf_idx, , drop = FALSE] * ranked[target_idx, , drop = FALSE]) /
      (norms[tf_idx] * norms[target_idx])
    cor_abs[!is.finite(cor_abs)] <- 0
    cor_abs <- abs(cor_abs)
  }

  conf_prior <- if ("prior_weight" %in% colnames(prior_f)) {
    suppressWarnings(as.numeric(prior_f$prior_weight))
  } else {
    confidence_to_weight_v3(prior_f$confidence)
  }
  conf_prior[!is.finite(conf_prior) | conf_prior <= 0] <- 0
  edge_weight <- conf_prior * cor_abs

  prior_f$weight <- edge_weight
  prior_f <- prior_f %>%
    dplyr::filter(!is.na(weight), weight != 0) %>%
    dplyr::group_by(tf, target_gene) %>%
    dplyr::summarise(weight = mean(weight), .groups = "drop")
  if (nrow(prior_f) == 0) {
    stop("All edges removed after unsigned context weighting.")
  }

  gene_to_idx <- setNames(seq_along(valid_genes), valid_genes)
  i_idx <- gene_to_idx[prior_f$target_gene]
  j_idx <- gene_to_idx[prior_f$tf]

  W <- Matrix::sparseMatrix(
    i = i_idx,
    j = j_idx,
    x = prior_f$weight,
    dims = c(n_genes, n_genes),
    dimnames = list(valid_genes, valid_genes)
  )
  diag(W) <- 0
  W <- as(W, "dgCMatrix")

  cs <- Matrix::colSums(abs(W))
  cs[cs == 0] <- 1
  W <- W %*% Matrix::Diagonal(x = 1 / cs)
  W <- as(W, "dgCMatrix")
  rownames(W) <- valid_genes
  colnames(W) <- valid_genes

  message("    W done: n=", nrow(W), ", edges=", Matrix::nnzero(W))
  W
}


# ------------------------------------------------------------------------------
# Module 1b (v4-dev): GRN from GRNBoost2 importance, pruned by the curated prior
# ------------------------------------------------------------------------------
# importance_df: columns tf, target, importance (mean over GRNBoost2 runs; only pairs
# with non-zero importance in at least one run are present). Edges are kept only if the
# (tf, target) pair is also present in the curated prior (pruning, as in SCENIC where
# data-derived adjacencies are retained only when supported by independent evidence).
# The weight matrix W[target, tf] is row-normalized: W = importance / (row sum + lambda).
#
# Cell types without a GRN (2026-11-05): when GRNBoost2 could not model a cell type (fewer than
# two candidate TFs passed the step-1a gene filter; grnboost2_runs_v4.py then writes an empty
# table with status=fewer_than_2_tfs), learned no edge, or none of its edges is supported by the
# prior, the cell type gets an empty network (0 x 0, attr grn_status = "no_grn_<reason>").
# The core then does not propagate in it (delta = 0, FC = 1: expression unchanged), and its
# cells still send and receive in the communication step. A missing importance file is still
# an error.
empty_grn_v4 <- function(status, n_learned = 0L) {
  W <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(0L, 0L))
  attr(W, "normalization") <- "none_no_grn"
  attr(W, "row_lambda") <- NA_real_
  attr(W, "edge_weight_source") <- "none_no_grn"
  attr(W, "n_edges_learned") <- as.integer(n_learned)
  attr(W, "n_edges_after_prior_pruning") <- 0L
  attr(W, "grn_status") <- status
  W
}

is_no_grn_v4 <- function(W) {
  !is.null(W) && nrow(W) == 0 && startsWith(as.character(attr(W, "grn_status") %||% ""), "no_grn")
}

# Reason recorded by grnboost2_runs_v4.py in <tag>_grnboost2_meta.txt ("" when absent or "ok").
read_grnboost2_status_v4 <- function(meta_file) {
  if (!file.exists(meta_file)) return("")
  s <- grep("^status=", readLines(meta_file, warn = FALSE), value = TRUE)
  s <- if (length(s)) trimws(sub("^status=", "", s[[1]])) else ""
  if (identical(s, "ok")) "" else s
}

build_grn_from_importance_v4 <- function(importance_df,
                                         prior_net,
                                         row_lambda = "auto",
                                         cell_type = NA_character_,
                                         no_grn_reason = "") {
  need <- c("tf", "target", "importance")
  if (!all(need %in% colnames(importance_df))) stop("importance table needs columns: ", paste(need, collapse = ", "))
  imp <- importance_df[is.finite(importance_df$importance) & importance_df$importance > 0, need, drop = FALSE]
  imp$tf <- normalize_gene_symbol_v3(imp$tf)
  imp$target <- normalize_gene_symbol_v3(imp$target)
  imp <- imp[imp$tf != imp$target, , drop = FALSE]
  prior_key <- unique(paste(normalize_gene_symbol_v3(prior_net$tf), normalize_gene_symbol_v3(prior_net$target_gene), sep = "->"))
  n_learned <- nrow(imp)
  if (nzchar(no_grn_reason) && n_learned > 0) {
    stop(sprintf("GRNBoost2 meta file of cell type %s says '%s' but its importance table has %d edges", cell_type, no_grn_reason, n_learned))
  }
  if (n_learned == 0) {
    status <- paste0("no_grn_", if (nzchar(no_grn_reason)) no_grn_reason else "no_learned_edge")
    warning(sprintf("cell type %s has no GRN (%s): perturbation is not propagated in it; its cells still take part in communication", cell_type, status), call. = FALSE)
    message(sprintf("    [%s] no GRN (%s)", cell_type, status))
    return(empty_grn_v4(status, 0L))
  }
  imp <- imp[paste(imp$tf, imp$target, sep = "->") %in% prior_key, , drop = FALSE]
  if (nrow(imp) == 0) {
    warning(sprintf("cell type %s has no GRN (no_grn_no_edge_after_prior_pruning, %d learned edges): perturbation is not propagated in it; its cells still take part in communication", cell_type, n_learned), call. = FALSE)
    message(sprintf("    [%s] GRNBoost2 edges=%d -> after prior pruning=0 | no GRN", cell_type, n_learned))
    return(empty_grn_v4("no_grn_no_edge_after_prior_pruning", n_learned))
  }
  imp <- imp %>% dplyr::group_by(tf, target) %>% dplyr::summarise(importance = mean(importance), .groups = "drop")
  genes <- sort(unique(c(imp$tf, imp$target)))
  id <- stats::setNames(seq_along(genes), genes)
  W <- Matrix::sparseMatrix(i = id[imp$target], j = id[imp$tf], x = imp$importance,
                            dims = rep(length(genes), 2), dimnames = list(genes, genes))
  diag(W) <- 0
  rs <- Matrix::rowSums(W)
  lam <- if (is.character(row_lambda) && identical(tolower(row_lambda), "auto")) stats::median(rs[rs > 0]) else suppressWarnings(as.numeric(row_lambda))
  if (length(lam) != 1L || !is.finite(lam) || lam < 0) stop("row_lambda must be 'auto' or a non-negative number")
  denom <- rs + lam; denom[denom == 0] <- 1
  W <- as(Matrix::Diagonal(x = 1 / denom) %*% W, "dgCMatrix")
  rownames(W) <- genes; colnames(W) <- genes
  attr(W, "normalization") <- "row_in_degree_plus_lambda"
  attr(W, "row_lambda") <- lam
  attr(W, "edge_weight_source") <- "grnboost2_importance_pruned_by_prior"
  attr(W, "n_edges_learned") <- n_learned
  attr(W, "n_edges_after_prior_pruning") <- nrow(imp)
  attr(W, "grn_status") <- "grn_built"
  message(sprintf("    [%s] GRNBoost2 edges=%d -> after prior pruning=%d | genes=%d | row_lambda=%.4g",
                  cell_type, n_learned, nrow(imp), length(genes), lam))
  W
}


# ------------------------------------------------------------------------------
# Module 2: target-class-aware seed
# ------------------------------------------------------------------------------

standardize_bridge_nodes_v3 <- function(nodes_df) {
  if (is.null(nodes_df) || nrow(nodes_df) == 0) {
    return(data.frame(
      gene_symbol = character(0),
      node_type = character(0),
      allow_as_seed = logical(0),
      allow_as_receiver_bridge = logical(0),
      source_db = character(0),
      axis_family = character(0),
      stringsAsFactors = FALSE
    ))
  }

  gc <- pick_first_col_v3(nodes_df, c("gene_symbol", "gene", "node", "symbol"))
  tc <- pick_first_col_v3(nodes_df, c("node_type", "type", "kind"))
  seed_col <- pick_first_col_v3(nodes_df, c("allow_as_seed", "seed", "is_seed"))
  recv_col <- pick_first_col_v3(nodes_df, c("allow_as_receiver_bridge", "receiver_bridge", "is_receiver_bridge"))
  src_col <- pick_first_col_v3(nodes_df, c("source_db", "source", "db"))
  fam_col <- pick_first_col_v3(nodes_df, c("axis_family", "family", "pathway"))

  if (is.null(gc) || is.null(tc)) {
    stop("bridge_nodes must contain gene_symbol/node_type columns.")
  }

  out <- data.frame(
    gene_symbol = as.character(nodes_df[[gc]]),
    node_type = tolower(as.character(nodes_df[[tc]])),
    allow_as_seed = if (is.null(seed_col)) FALSE else to_bool_v3(nodes_df[[seed_col]]),
    allow_as_receiver_bridge = if (is.null(recv_col)) FALSE else to_bool_v3(nodes_df[[recv_col]]),
    source_db = if (is.null(src_col)) "manual_curated" else as.character(nodes_df[[src_col]]),
    axis_family = if (is.null(fam_col)) "unspecified" else as.character(nodes_df[[fam_col]]),
    stringsAsFactors = FALSE
  )
  allowed_node_types <- c("ligand", "receptor", "signaling", "tf", "target")
  out <- out %>%
    dplyr::filter(!is.na(gene_symbol), nzchar(gene_symbol), node_type %in% allowed_node_types) %>%
    dplyr::group_by(gene_symbol, node_type) %>%
    dplyr::summarise(
      allow_as_seed = any(allow_as_seed),
      allow_as_receiver_bridge = any(allow_as_receiver_bridge),
      source_db = dplyr::first(source_db),
      axis_family = dplyr::first(axis_family),
      .groups = "drop"
    )
  out
}

standardize_bridge_edges_v3 <- function(edges_df) {
  if (is.null(edges_df) || nrow(edges_df) == 0) {
    return(data.frame(
      src_gene = character(0),
      dst_gene = character(0),
      src_type = character(0),
      dst_type = character(0),
      edge_type = character(0),
      sign = numeric(0),
      confidence = numeric(0),
      directed = logical(0),
      source_db = character(0),
      axis_family = character(0),
      stringsAsFactors = FALSE
    ))
  }

  if (all(c("receptor", "tf") %in% colnames(edges_df))) {
    wc <- pick_first_col_v3(edges_df, c("weight", "score", "confidence"))
    sc <- pick_first_col_v3(edges_df, c("source_db", "source", "db"))
    fc <- pick_first_col_v3(edges_df, c("axis_family", "family", "pathway"))
    out <- data.frame(
      src_gene = as.character(edges_df$receptor),
      dst_gene = as.character(edges_df$tf),
      src_type = "receptor",
      dst_type = "tf",
      edge_type = "receptor_tf",
      sign = 1,
      confidence = if (is.null(wc)) 1 else as.numeric(edges_df[[wc]]),
      directed = TRUE,
      source_db = if (is.null(sc)) "manual_curated" else as.character(edges_df[[sc]]),
      axis_family = if (is.null(fc)) "unspecified" else as.character(edges_df[[fc]]),
      stringsAsFactors = FALSE
    )
  } else if (all(c("ligand", "receptor") %in% colnames(edges_df)) && !"edge_type" %in% colnames(edges_df)) {
    wc <- pick_first_col_v3(edges_df, c("weight", "score", "confidence"))
    sc <- pick_first_col_v3(edges_df, c("source_db", "source", "db"))
    fc <- pick_first_col_v3(edges_df, c("axis_family", "family", "pathway"))
    out <- data.frame(
      src_gene = as.character(edges_df$ligand),
      dst_gene = as.character(edges_df$receptor),
      src_type = "ligand",
      dst_type = "receptor",
      edge_type = "ligand_receptor",
      sign = 1,
      confidence = if (is.null(wc)) 1 else as.numeric(edges_df[[wc]]),
      directed = TRUE,
      source_db = if (is.null(sc)) "manual_curated" else as.character(edges_df[[sc]]),
      axis_family = if (is.null(fc)) "unspecified" else as.character(edges_df[[fc]]),
      stringsAsFactors = FALSE
    )
  } else {
    sc <- pick_first_col_v3(edges_df, c("src_gene", "source", "from"))
    dc <- pick_first_col_v3(edges_df, c("dst_gene", "target", "to"))
    stc <- pick_first_col_v3(edges_df, c("src_type", "source_type", "from_type"))
    dtc <- pick_first_col_v3(edges_df, c("dst_type", "target_type", "to_type"))
    etc <- pick_first_col_v3(edges_df, c("edge_type", "type"))
    sgc <- pick_first_col_v3(edges_df, c("sign", "mor"))
    cfc <- pick_first_col_v3(edges_df, c("confidence", "weight", "score"))
    dirc <- pick_first_col_v3(edges_df, c("directed", "is_directed", "direction_supported"))
    dbc <- pick_first_col_v3(edges_df, c("source_db", "source", "db"))
    fac <- pick_first_col_v3(edges_df, c("axis_family", "family", "pathway"))
    if (is.null(sc) || is.null(dc) || is.null(stc) || is.null(dtc) || is.null(etc)) {
      stop("bridge_edges must contain src/dst/type columns or receptor/tf columns.")
    }
    out <- data.frame(
      src_gene = as.character(edges_df[[sc]]),
      dst_gene = as.character(edges_df[[dc]]),
      src_type = tolower(as.character(edges_df[[stc]])),
      dst_type = tolower(as.character(edges_df[[dtc]])),
      edge_type = tolower(as.character(edges_df[[etc]])),
      sign = if (is.null(sgc)) 1 else as.numeric(edges_df[[sgc]]),
      confidence = if (is.null(cfc)) 1 else as.numeric(edges_df[[cfc]]),
      directed = if (is.null(dirc)) TRUE else to_bool_v3(edges_df[[dirc]]),
      source_db = if (is.null(dbc)) "manual_curated" else as.character(edges_df[[dbc]]),
      axis_family = if (is.null(fac)) "unspecified" else as.character(edges_df[[fac]]),
      stringsAsFactors = FALSE
    )
  }

  out$confidence[is.na(out$confidence)] <- 0
  out$sign[is.na(out$sign) | out$sign == 0] <- 1
  out$directed[is.na(out$directed)] <- TRUE
  allowed_node_types <- c("ligand", "receptor", "signaling", "tf", "target")
  allowed_edge_types <- c(
    "ligand_receptor",
    "receptor_signaling",
    "signaling_signaling",
    "receptor_tf",
    "tf_target"
  )
  out <- out %>%
    dplyr::filter(
      !is.na(src_gene), !is.na(dst_gene), nzchar(src_gene), nzchar(dst_gene),
      edge_type %in% allowed_edge_types,
      src_type %in% allowed_node_types,
      dst_type %in% allowed_node_types,
      directed %in% TRUE
    ) %>%
    dplyr::group_by(src_gene, dst_gene, src_type, dst_type, edge_type, source_db, axis_family) %>%
    dplyr::summarise(
      sign = dplyr::first(sign),
      confidence = max(confidence),
      directed = any(directed),
      .groups = "drop"
    )
  out
}

derive_bridge_nodes_v3 <- function(bridge_edges) {
  if (is.null(bridge_edges) || nrow(bridge_edges) == 0) {
    return(standardize_bridge_nodes_v3(NULL))
  }
  src_nodes <- data.frame(
    gene_symbol = bridge_edges$src_gene,
    node_type = bridge_edges$src_type,
    allow_as_seed = bridge_edges$src_type %in% c("ligand", "receptor", "tf"),
    allow_as_receiver_bridge = bridge_edges$src_type %in% c("receptor", "signaling", "tf"),
    source_db = bridge_edges$source_db,
    axis_family = bridge_edges$axis_family,
    stringsAsFactors = FALSE
  )
  dst_nodes <- data.frame(
    gene_symbol = bridge_edges$dst_gene,
    node_type = bridge_edges$dst_type,
    allow_as_seed = bridge_edges$dst_type == "tf",
    allow_as_receiver_bridge = bridge_edges$dst_type %in% c("receptor", "signaling", "tf"),
    source_db = bridge_edges$source_db,
    axis_family = bridge_edges$axis_family,
    stringsAsFactors = FALSE
  )
  standardize_bridge_nodes_v3(rbind(src_nodes, dst_nodes))
}

normalize_focus_receptors_v3 <- function(focus_receptors = NULL) {
  if (is.null(focus_receptors) || length(focus_receptors) == 0) return(character(0))
  parts <- unlist(strsplit(paste(as.character(focus_receptors), collapse = ","), "[,;|\\s]+", perl = TRUE), use.names = FALSE)
  parts <- normalize_gene_symbol_v3(parts)
  unique(parts[nzchar(parts)])
}

infer_bridge_focus_receptors_v3 <- function(drug_target, target_class, lr_db) {
  target_class <- tolower(trimws(as.character(target_class %||% "")))
  drug_target <- normalize_gene_symbol_v3(drug_target)
  if (!nzchar(drug_target)) return(character(0))
  if (identical(target_class, "receptor")) return(drug_target)
  if (!identical(target_class, "ligand") || is.null(lr_db) || nrow(lr_db) == 0) return(character(0))
  if (!all(c("ligand_subunits", "receptor_subunits") %in% colnames(lr_db))) {
    lr_db <- standardize_lr_database_v3(lr_db)
  }
  sub <- lr_db[axis_side_has_gene_v3(lr_db$ligand_subunits, drug_target), , drop = FALSE]
  if (nrow(sub) == 0) return(character(0))
  normalize_focus_receptors_v3(sub$receptor_subunits)
}

build_receptor_tf_map_from_bridge_v3 <- function(bridge_edges,
                                                 focus_receptors = NULL,
                                                 focus_signaling_roots = NULL,
                                                 max_path_depth = 4L) {
  if (is.null(bridge_edges) || nrow(bridge_edges) == 0) return(NULL)
  focus_receptors <- normalize_focus_receptors_v3(focus_receptors)
  focus_signaling_roots <- normalize_focus_receptors_v3(focus_signaling_roots)
  has_focus <- length(focus_receptors) > 0
  max_path_depth <- suppressWarnings(as.integer(max_path_depth))
  if (!is.finite(max_path_depth) || is.na(max_path_depth) || max_path_depth < 1L) max_path_depth <- 4L

  direct <- bridge_edges[bridge_edges$edge_type == "receptor_tf", , drop = FALSE]
  focus_roots <- union(focus_receptors, focus_signaling_roots)
  if (length(focus_roots) > 0 && nrow(direct) > 0) {
    direct <- direct[direct$src_gene %in% focus_roots, , drop = FALSE]
  }
  rows <- list()
  idx <- 1L
  if (nrow(direct) > 0) {
    rows[[idx]] <- data.frame(
      receptor = direct$src_gene,
      tf = direct$dst_gene,
      weight = abs(as.numeric(direct$confidence)),
      source_db = direct$source_db,
      axis_family = direct$axis_family,
      path_length = 1L,
      path_nodes = paste(direct$src_gene, direct$dst_gene, sep = "->"),
      stringsAsFactors = FALSE
    )
    idx <- idx + 1L
  }

  path_edges <- bridge_edges[
    bridge_edges$edge_type %in% c("receptor_signaling", "signaling_signaling", "receptor_tf") &
      bridge_edges$src_type %in% c("receptor", "signaling") &
      bridge_edges$dst_type %in% c("signaling", "tf"),
    ,
    drop = FALSE
  ]
  if (nrow(path_edges) > 0) {
    adj <- split(seq_len(nrow(path_edges)), path_edges$src_gene)
    signaling_roots <- intersect(focus_signaling_roots, unique(path_edges$src_gene))
    receptors <- if (length(focus_signaling_roots) > 0) {
      # A focused signaling run should traverse only the requested roots;
      # otherwise the full receptor bridge is unnecessarily enumerated.
      signaling_roots
    } else {
      receptor_roots <- sort(unique(path_edges$src_gene[path_edges$src_type == "receptor"]))
      if (has_focus) intersect(receptor_roots, focus_receptors) else receptor_roots
    }
    for (rec in receptors) {
      frontier <- list(list(
        node = rec,
        confidence = 1,
        depth = 0L,
        path = rec,
        source_db = character(0),
        axis_family = character(0)
      ))
      best <- setNames(0, rec)
      while (length(frontier) > 0) {
        cur <- frontier[[1]]
        frontier <- frontier[-1]
        if (cur$depth >= max_path_depth) next
        eids <- adj[[cur$node]]
        if (is.null(eids) || length(eids) == 0) next
        for (eid in eids) {
          e <- path_edges[eid, , drop = FALSE]
          nxt <- as.character(e$dst_gene[[1]])
          if (!nzchar(nxt) || nxt %in% cur$path) next
          next_conf <- as.numeric(cur$confidence) * max(as.numeric(e$confidence[[1]]), 0)
          if (!is.finite(next_conf) || next_conf <= 0) next
          next_depth <- as.integer(cur$depth) + 1L
          next_path <- c(cur$path, nxt)
          next_source <- unique(c(cur$source_db, unlist(strsplit(as.character(e$source_db[[1]]), ";", fixed = TRUE), use.names = FALSE)))
          next_family <- unique(c(cur$axis_family, unlist(strsplit(as.character(e$axis_family[[1]]), ";", fixed = TRUE), use.names = FALSE)))
          prev_best <- if (nxt %in% names(best)) best[[nxt]] else 0
          if (next_conf <= prev_best && as.character(e$dst_type[[1]]) != "tf") next
          best[[nxt]] <- max(prev_best, next_conf)
          if (as.character(e$dst_type[[1]]) == "tf") {
            rows[[idx]] <- data.frame(
              receptor = rec,
              tf = nxt,
              weight = next_conf * (0.8 ^ max(0L, next_depth - 1L)),
              source_db = paste(sort(unique(next_source[nzchar(next_source)])), collapse = ";"),
              axis_family = paste(sort(unique(next_family[nzchar(next_family)])), collapse = ";"),
              path_length = next_depth,
              path_nodes = paste(next_path, collapse = "->"),
              stringsAsFactors = FALSE
            )
            idx <- idx + 1L
          } else {
            frontier[[length(frontier) + 1L]] <- list(
              node = nxt,
              confidence = next_conf,
              depth = next_depth,
              path = next_path,
              source_db = next_source,
              axis_family = next_family
            )
          }
        }
      }
    }
  }

  if (length(rows) == 0) return(NULL)
  out <- dplyr::bind_rows(rows)
  out$weight[is.na(out$weight)] <- 0
  out$source_db[is.na(out$source_db) | !nzchar(out$source_db)] <- "global_bridge_union"
  out$axis_family[is.na(out$axis_family) | !nzchar(out$axis_family)] <- "GLOBAL"
  out <- out[nzchar(out$receptor) & nzchar(out$tf), , drop = FALSE]
  if (nrow(out) == 0) return(NULL)
  out %>%
    dplyr::group_by(receptor, tf) %>%
    dplyr::arrange(path_length, dplyr::desc(abs(weight)), .by_group = TRUE) %>%
    dplyr::summarise(
      weight = dplyr::first(weight),
      source_db = dplyr::first(source_db),
      axis_family = dplyr::first(axis_family),
      path_length = dplyr::first(path_length),
      path_nodes = dplyr::first(path_nodes),
      .groups = "drop"
    )
}

normalize_receptor_tf_map_input_v3 <- function(receptor_to_tf_map) {
  if (is.null(receptor_to_tf_map)) return(NULL)
  if (is.list(receptor_to_tf_map)) {
    rows <- vector("list", 0)
    idx <- 1L
    for (receptor in names(receptor_to_tf_map)) {
      item <- receptor_to_tf_map[[receptor]]
      if (is.null(item)) next
      if (is.numeric(item) && !is.null(names(item))) {
        rows[[idx]] <- data.frame(
          receptor = receptor,
          tf = names(item),
          weight = as.numeric(item),
          source_db = "manual_curated",
          axis_family = "unspecified",
          stringsAsFactors = FALSE
        )
        idx <- idx + 1L
      } else if (is.data.frame(item)) {
        tc <- pick_first_col_v3(item, c("tf", "target", "to"))
        wc <- pick_first_col_v3(item, c("weight", "score", "confidence"))
        sc <- pick_first_col_v3(item, c("source_db", "source", "db"))
        fc <- pick_first_col_v3(item, c("axis_family", "family", "pathway"))
        if (is.null(tc)) next
        rows[[idx]] <- data.frame(
          receptor = receptor,
          tf = as.character(item[[tc]]),
          weight = if (is.null(wc)) 1 else as.numeric(item[[wc]]),
          source_db = if (is.null(sc)) "manual_curated" else as.character(item[[sc]]),
          axis_family = if (is.null(fc)) "unspecified" else as.character(item[[fc]]),
          stringsAsFactors = FALSE
        )
        idx <- idx + 1L
      }
    }
    if (length(rows) == 0) return(NULL)
    return(normalize_receptor_tf_map_input_v3(dplyr::bind_rows(rows)))
  }
  if (is.data.frame(receptor_to_tf_map)) {
    rc <- pick_first_col_v3(receptor_to_tf_map, c("receptor", "source", "from"))
    tc <- pick_first_col_v3(receptor_to_tf_map, c("tf", "target", "to"))
    wc <- pick_first_col_v3(receptor_to_tf_map, c("weight", "score", "confidence"))
    sc <- pick_first_col_v3(receptor_to_tf_map, c("source_db", "source", "db"))
    fc <- pick_first_col_v3(receptor_to_tf_map, c("axis_family", "family", "pathway"))
    if (is.null(rc) || is.null(tc)) return(NULL)
    out <- data.frame(
      receptor = as.character(receptor_to_tf_map[[rc]]),
      tf = as.character(receptor_to_tf_map[[tc]]),
      weight = if (is.null(wc)) 1 else as.numeric(receptor_to_tf_map[[wc]]),
      source_db = if (is.null(sc)) "manual_curated" else as.character(receptor_to_tf_map[[sc]]),
      axis_family = if (is.null(fc)) "unspecified" else as.character(receptor_to_tf_map[[fc]]),
      stringsAsFactors = FALSE
    )
    out$weight[is.na(out$weight)] <- 0
    return(out[nzchar(out$receptor) & nzchar(out$tf), , drop = FALSE])
  }
  if (is.character(receptor_to_tf_map) && length(receptor_to_tf_map) == 1 && nzchar(receptor_to_tf_map)) {
    df <- read_tabular_file_v3(receptor_to_tf_map)
    return(normalize_receptor_tf_map_input_v3(df))
  }
  NULL
}

load_bridge_prior_v3 <- function(bridge_nodes = NULL,
                                 bridge_edges = NULL,
                                 receptor_to_tf_map = NULL,
                                 focus_receptors = NULL,
                                 focus_signaling_roots = NULL,
                                 bridge_max_path_depth = 4L) {
  explicit_nodes <- c(
    if (is.character(bridge_nodes)) bridge_nodes else character(0),
    Sys.getenv("SPARWALK_BRIDGE_NODES", unset = "")
  )
  explicit_nodes <- split_bridge_paths_v3(explicit_nodes)
  if (length(explicit_nodes) > 0) {
    node_candidates_raw <- explicit_nodes
  } else {
    node_candidates_raw <- c(
      "./prior_db/bridge_union_v3_nodes.tsv",
      "~/ST-MIRank/prior_db/bridge_union_v3_nodes.tsv"
    )
  }

  explicit_edges <- c(
    if (is.character(bridge_edges)) bridge_edges else character(0),
    Sys.getenv("SPARWALK_BRIDGE_EDGES", unset = "")
  )
  explicit_edges <- split_bridge_paths_v3(explicit_edges)
  if (length(explicit_edges) > 0) {
    edge_candidates_raw <- explicit_edges
  } else {
    edge_candidates_raw <- c(
      "./prior_db/bridge_union_v3_edges.tsv",
      "~/ST-MIRank/prior_db/bridge_union_v3_edges.tsv"
    )
  }

  node_candidates <- unique(split_bridge_paths_v3(node_candidates_raw))
  edge_candidates <- unique(split_bridge_paths_v3(edge_candidates_raw))

  nodes_df <- if (is.data.frame(bridge_nodes)) bridge_nodes else NULL
  edges_df <- if (is.data.frame(bridge_edges)) bridge_edges else NULL
  node_sources_used <- character(0)
  edge_sources_used <- character(0)

  if (is.null(nodes_df)) {
    node_chunks <- list()
    idx_node <- 1L
    for (p in node_candidates) {
      df <- read_tabular_file_v3(p)
      if (!is.null(df) && nrow(df) > 0) {
        node_chunks[[idx_node]] <- df
        node_sources_used <- c(node_sources_used, p)
        idx_node <- idx_node + 1L
      }
    }
    if (length(node_chunks) > 0) {
      nodes_df <- dplyr::bind_rows(node_chunks)
    }
  }
  if (is.null(edges_df)) {
    edge_chunks <- list()
    idx_edge <- 1L
    for (p in edge_candidates) {
      df <- read_tabular_file_v3(p)
      if (!is.null(df) && nrow(df) > 0) {
        edge_chunks[[idx_edge]] <- df
        edge_sources_used <- c(edge_sources_used, p)
        idx_edge <- idx_edge + 1L
      }
    }
    if (length(edge_chunks) > 0) {
      edges_df <- dplyr::bind_rows(edge_chunks)
    }
  }

  bridge_edges_std <- standardize_bridge_edges_v3(edges_df)
  bridge_nodes_std <- standardize_bridge_nodes_v3(nodes_df)
  if (nrow(bridge_nodes_std) == 0 && nrow(bridge_edges_std) > 0) {
    bridge_nodes_std <- derive_bridge_nodes_v3(bridge_edges_std)
  }

  focus_receptors <- normalize_focus_receptors_v3(focus_receptors)
  focus_signaling_roots <- normalize_focus_receptors_v3(focus_signaling_roots)
  # A TF-target perturbation has no receptor/signaling relay entry. Avoid
  # enumerating the full bridge graph when no relay focus is active.
  bridge_rt_map <- if (length(focus_receptors) == 0 && length(focus_signaling_roots) == 0) {
    NULL
  } else {
    build_receptor_tf_map_from_bridge_v3(
      bridge_edges_std,
      focus_receptors = focus_receptors,
      focus_signaling_roots = focus_signaling_roots,
      max_path_depth = bridge_max_path_depth
    )
  }
  receptor_to_tf_std <- normalize_receptor_tf_map_input_v3(receptor_to_tf_map)
  if (is.null(receptor_to_tf_std)) {
    receptor_to_tf_final <- bridge_rt_map
  } else if (is.null(bridge_rt_map) || nrow(bridge_rt_map) == 0) {
    receptor_to_tf_final <- receptor_to_tf_std
  } else {
    receptor_to_tf_final <- dplyr::bind_rows(
      receptor_to_tf_std,
      bridge_rt_map
    ) %>%
      dplyr::group_by(receptor, tf) %>%
      dplyr::summarise(
        weight = max(weight, na.rm = TRUE),
        source_db = dplyr::first(source_db),
        axis_family = dplyr::first(axis_family),
        .groups = "drop"
      )
  }

  diagnostics <- data.frame(
    bridge_nodes_n = nrow(bridge_nodes_std),
    bridge_edges_n = nrow(bridge_edges_std),
    bridge_lr_edges_n = sum(bridge_edges_std$edge_type == "ligand_receptor"),
    bridge_receptor_signaling_edges_n = sum(bridge_edges_std$edge_type == "receptor_signaling"),
    bridge_signaling_signaling_edges_n = sum(bridge_edges_std$edge_type == "signaling_signaling"),
    bridge_receptor_tf_edges_n = sum(bridge_edges_std$edge_type == "receptor_tf"),
    bridge_tf_target_edges_n = sum(bridge_edges_std$edge_type == "tf_target"),
    bridge_focus_receptor_n = length(focus_receptors),
    bridge_focus_receptors = paste(focus_receptors, collapse = ";"),
    bridge_focus_signaling_root_n = length(focus_signaling_roots),
    bridge_focus_signaling_roots = paste(focus_signaling_roots, collapse = ";"),
    bridge_receptor_tf_map_n = if (is.null(receptor_to_tf_final)) 0L else nrow(receptor_to_tf_final),
    bridge_tf_n = length(unique(bridge_nodes_std$gene_symbol[bridge_nodes_std$node_type == "tf"])),
    bridge_node_sources_n = length(unique(node_sources_used)),
    bridge_edge_sources_n = length(unique(edge_sources_used)),
    bridge_node_sources = paste(unique(node_sources_used), collapse = ";"),
    bridge_edge_sources = paste(unique(edge_sources_used), collapse = ";"),
    stringsAsFactors = FALSE
  )

  list(
    bridge_nodes = bridge_nodes_std,
    bridge_edges = bridge_edges_std,
    receptor_to_tf_map = receptor_to_tf_final,
    diagnostics = diagnostics
  )
}

build_gene_family_lookup_v3 <- function(bridge_nodes = NULL, bridge_edges = NULL) {
  rows <- list()

  if (!is.null(bridge_nodes) && nrow(bridge_nodes) > 0) {
    rows[[length(rows) + 1L]] <- data.frame(
      gene = as.character(bridge_nodes$gene_symbol),
      axis_family = as.character(bridge_nodes$axis_family),
      stringsAsFactors = FALSE
    )
  }
  if (!is.null(bridge_edges) && nrow(bridge_edges) > 0) {
    rows[[length(rows) + 1L]] <- data.frame(
      gene = as.character(bridge_edges$src_gene),
      axis_family = as.character(bridge_edges$axis_family),
      stringsAsFactors = FALSE
    )
    rows[[length(rows) + 1L]] <- data.frame(
      gene = as.character(bridge_edges$dst_gene),
      axis_family = as.character(bridge_edges$axis_family),
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0) return(list())

  fam_df <- dplyr::bind_rows(rows)
  fam_df <- fam_df %>%
    dplyr::mutate(
      gene = trimws(as.character(gene)),
      axis_family = trimws(as.character(axis_family))
    ) %>%
    dplyr::filter(
      !is.na(gene), nzchar(gene),
      !is.na(axis_family), nzchar(axis_family),
      tolower(axis_family) != "unspecified"
    ) %>%
    dplyr::distinct(gene, axis_family)
  if (nrow(fam_df) == 0) return(list())

  split(fam_df$axis_family, fam_df$gene)
}

lookup_gene_families_v3 <- function(gene, gene_family_lookup) {
  if (is.null(gene_family_lookup) || length(gene_family_lookup) == 0) return(character(0))
  fam <- gene_family_lookup[[as.character(gene)]]
  unique(trimws(as.character(fam %||% character(0))))
}

axis_matches_target_family_v3 <- function(ligand, receptor, target_families, gene_family_lookup) {
  target_families <- unique(as.character(target_families))
  target_families <- target_families[nzchar(target_families)]
  if (length(target_families) == 0) return(TRUE)
  lf <- lookup_gene_families_v3(ligand, gene_family_lookup)
  rf <- lookup_gene_families_v3(receptor, gene_family_lookup)
  length(intersect(c(lf, rf), target_families)) > 0
}

safe_named_lookup_v3 <- function(named_vec, keys, default = 0) {
  keys <- as.character(keys)
  out <- rep(default, length(keys))
  if (!is.null(named_vec) && length(named_vec) > 0 && !is.null(names(named_vec))) {
    m <- match(keys, names(named_vec))
    hit <- !is.na(m)
    out[hit] <- as.numeric(named_vec[m[hit]])
  }
  out
}

extract_receptor_tf_weights_v3 <- function(receptor, receptor_to_tf_map) {
  if (is.null(receptor_to_tf_map)) {
    return(NULL)
  }

  if (is.data.frame(receptor_to_tf_map)) {
    rc <- pick_first_col_v3(receptor_to_tf_map, c("receptor", "source", "from"))
    tc <- pick_first_col_v3(receptor_to_tf_map, c("tf", "target", "to"))
    wc <- pick_first_col_v3(receptor_to_tf_map, c("weight", "score", "confidence"))
    if (is.null(rc) || is.null(tc)) return(NULL)

    sub <- receptor_to_tf_map[as.character(receptor_to_tf_map[[rc]]) == receptor, , drop = FALSE]
    if (nrow(sub) == 0) return(NULL)

    tf <- as.character(sub[[tc]])
    if (is.null(wc)) {
      w <- rep(1, length(tf))
    } else {
      w <- as.numeric(sub[[wc]])
      w[is.na(w)] <- 0
    }
    names(w) <- tf
    w <- tapply(abs(w), names(w), sum)
    return(stats::setNames(as.numeric(w), names(w)))
  }

  if (is.list(receptor_to_tf_map)) {
    item <- receptor_to_tf_map[[receptor]]
    if (is.null(item)) return(NULL)

    if (is.numeric(item) && !is.null(names(item))) {
      return(abs(item))
    }
    if (is.data.frame(item)) {
      tc <- pick_first_col_v3(item, c("tf", "target", "to"))
      wc <- pick_first_col_v3(item, c("weight", "score", "confidence"))
      if (is.null(tc)) return(NULL)
      tf <- as.character(item[[tc]])
      w <- if (is.null(wc)) rep(1, length(tf)) else as.numeric(item[[wc]])
      w[is.na(w)] <- 0
      names(w) <- tf
      w <- tapply(abs(w), names(w), sum)
      return(stats::setNames(as.numeric(w), names(w)))
    }
  }

  NULL
}

extract_ligand_receptor_weights_v3 <- function(ligand, ligand_receptor_db) {
  if (is.null(ligand_receptor_db) || nrow(ligand_receptor_db) == 0) {
    return(NULL)
  }
  lr_db <- standardize_lr_database_v3(ligand_receptor_db)
  sub <- lr_db[
    lr_db$ligand == ligand | axis_side_has_gene_v3(lr_db$ligand_subunits, ligand),
    ,
    drop = FALSE
  ]
  if (nrow(sub) == 0) return(NULL)
  vals <- numeric(0)
  for (i in seq_len(nrow(sub))) {
    recs <- split_lr_subunits_v3(sub$receptor_subunits[[i]])
    if (length(recs) == 0) recs <- sub$receptor[[i]]
    wi <- as.numeric(sub$weight[[i]])
    if (!is.finite(wi)) wi <- 0
    add <- rep(wi, length(recs))
    names(add) <- recs
    vals <- c(vals, add)
  }
  if (length(vals) == 0) return(NULL)
  w <- vals
  w[is.na(w)] <- 0
  w <- tapply(w, names(w), sum)
  stats::setNames(as.numeric(w), names(w))
}


construct_target_seed_v3 <- function(drug_target,
                                     target_class = c("tf", "receptor", "ligand", "signaling"),
                                     cell_type = NULL,
                                     gene_list,
                                     receptor_to_tf_map = NULL,
                                     ligand_receptor_db = NULL,
                                     receptor_expression = NULL,
                                     bridge_top_k_tfs = 3,
                                     bridge_receptor_tf_conf_min = 0,
                                     bridge_top_k_receptors = 2,
                                     bridge_lr_conf_min = 0.2,
                                     seed_value = -1) {
  target_class <- match.arg(tolower(target_class), c("tf", "receptor", "ligand", "signaling"))
  genes <- unique(as.character(gene_list))
  delta <- stats::setNames(rep(0, length(genes)), genes)
  q_seed <- stats::setNames(rep(0, length(genes)), genes)

  top_k_tfs <- sanitize_top_k_v3(bridge_top_k_tfs, default_value = Inf)
  top_k_receptors <- sanitize_top_k_v3(bridge_top_k_receptors, default_value = Inf)
  rt_conf_min <- sanitize_nonnegative_v3(bridge_receptor_tf_conf_min, default_value = 0)
  lr_conf_min <- sanitize_nonnegative_v3(bridge_lr_conf_min, default_value = 0)

  notes <- character(0)
  receptor_candidates <- character(0)
  bridge_receptors_used <- character(0)
  bridge_tfs_used <- character(0)
  bridge_entry_modes <- character(0)

  if (drug_target %in% genes) {
    delta[drug_target] <- seed_value
  } else {
    notes <- c(notes, "drug_target_not_in_grn_gene_space")
  }

  if (target_class == "tf") {
    if (drug_target %in% genes) {
      q_seed[drug_target] <- seed_value
      notes <- c(notes, "tf_seed_direct")
    } else {
      notes <- c(notes, "tf_target_missing_no_grn_seed")
    }
  }

  if (target_class == "receptor") {
    map_w <- extract_receptor_tf_weights_v3(drug_target, receptor_to_tf_map)
    if (is.null(map_w) || length(map_w) == 0) {
      # v3-lite degradation: no receptor->TF prior, only keep communication-layer impact
      q_seed[] <- 0
      notes <- c(notes, "no_receptor_to_tf_map_grn_seed_degraded_to_zero")
    } else {
      map_w <- abs(map_w[!is.na(names(map_w)) & nzchar(names(map_w)) & is.finite(map_w)])
      if (rt_conf_min > 0) {
        map_w <- map_w[abs(map_w) >= rt_conf_min]
      }
      if (length(map_w) == 0) {
        q_seed[] <- 0
        notes <- c(notes, "receptor_tf_edges_below_conf_threshold")
      } else {
        receptor_support <- 1
        if (!is.null(receptor_expression) && drug_target %in% names(receptor_expression)) {
          receptor_support <- scale_expression_support_v3(receptor_expression[[drug_target]])
        }
        # Tightened order: confidence filter -> expression support -> top-K.
        w <- as.numeric(map_w) * receptor_support
        names(w) <- names(map_w)
        w <- w[is.finite(w) & abs(w) > 0]
        w <- w[intersect(names(w), genes)]
        if (sum(abs(w)) > 0) {
          w <- top_k_named_weights_v3(w, k = top_k_tfs, use_abs = TRUE)
          tf_keep <- names(w)
          if (length(tf_keep) == 0) {
            q_seed[] <- 0
            notes <- c(notes, "receptor_to_tf_map_found_but_no_tf_overlap")
          } else {
            w <- as.numeric(w[tf_keep])
            names(w) <- tf_keep
            w <- w / sum(abs(w))
            q_seed[tf_keep] <- seed_value * w
            bridge_receptors_used <- union(bridge_receptors_used, drug_target)
            bridge_tfs_used <- union(bridge_tfs_used, tf_keep)
            notes <- c(notes, "receptor_seed_mapped_to_tf")
            if (receptor_support != 1) {
              notes <- c(notes, "receptor_seed_scaled_by_receiver_expression")
            }
          }
        } else {
          q_seed[] <- 0
          notes <- c(notes, "receptor_tf_bridge_zero_after_expression_scaling")
        }
      }
    }
  }

  if (target_class == "signaling") {
    # A signaling target is a relay root. Convert its bridge path to a single
    # TF seed, so relay nodes cannot re-enter as additional perturbation seeds.
    map_w <- extract_receptor_tf_weights_v3(drug_target, receptor_to_tf_map)
    if (is.null(map_w) || length(map_w) == 0) {
      q_seed[] <- 0
      notes <- c(notes, "signaling_to_tf_map_missing_no_grn_seed")
    } else {
      map_w <- abs(map_w[!is.na(names(map_w)) & nzchar(names(map_w)) & is.finite(map_w)])
      if (rt_conf_min > 0) map_w <- map_w[map_w >= rt_conf_min]
      map_w <- map_w[intersect(names(map_w), genes)]
      map_w <- top_k_named_weights_v3(map_w, k = top_k_tfs, use_abs = TRUE)
      if (length(map_w) == 0 || sum(abs(map_w)) <= 0) {
        q_seed[] <- 0
        notes <- c(notes, "signaling_to_tf_map_no_tf_overlap")
      } else {
        w <- as.numeric(map_w)
        names(w) <- names(map_w)
        w <- w / sum(abs(w))
        q_seed[names(w)] <- seed_value * w
        bridge_tfs_used <- union(bridge_tfs_used, names(w))
        bridge_entry_modes <- union(bridge_entry_modes, "signaling_to_tf")
        notes <- c(notes, "signaling_seed_mapped_to_tf")
      }
    }
  }

  if (target_class == "ligand") {
    receptor_route <- numeric(0)
    target_signaling_route <- numeric(0)
    lr_w <- extract_ligand_receptor_weights_v3(drug_target, ligand_receptor_db)
    if (!is.null(lr_w) && length(lr_w) > 0 && lr_conf_min > 0) {
      lr_w <- lr_w[lr_w >= lr_conf_min]
    }
    if (!is.null(lr_w) && length(lr_w) > 0) {
      receptor_support <- stats::setNames(rep(1, length(lr_w)), names(lr_w))
      if (!is.null(receptor_expression)) {
        rec_hit <- intersect(names(lr_w), names(receptor_expression))
        if (length(rec_hit) > 0) {
          receptor_support[rec_hit] <- scale_expression_support_v3(receptor_expression[rec_hit])
        }
      }
      receptor_scores <- as.numeric(lr_w) * as.numeric(receptor_support[names(lr_w)])
      names(receptor_scores) <- names(lr_w)
      receptor_scores <- receptor_scores[is.finite(receptor_scores) & receptor_scores > 0]
      if (length(receptor_scores) > 0) {
        receptor_scores <- top_k_named_weights_v3(receptor_scores, k = top_k_receptors, use_abs = FALSE)
        receptor_candidates <- names(receptor_scores)
      }
    }

    if (length(receptor_candidates) == 0) {
      if (is.null(lr_w) || length(lr_w) == 0) {
        notes <- c(notes, "ligand_has_no_receptor_in_lr_db_grn_seed_degraded_to_zero")
      } else {
        notes <- c(notes, "ligand_receptors_zero_after_expression_or_topk_filter")
      }
    } else {
      tf_acc <- numeric(0)
      for (r in receptor_candidates) {
        map_w <- extract_receptor_tf_weights_v3(r, receptor_to_tf_map)
        if (is.null(map_w) || length(map_w) == 0) next
        map_w <- abs(map_w[!is.na(names(map_w)) & nzchar(names(map_w)) & is.finite(map_w)])
        if (rt_conf_min > 0) {
          map_w <- map_w[abs(map_w) >= rt_conf_min]
        }
        if (length(map_w) == 0) next
        wr <- 1
        if (!is.null(receptor_expression) && r %in% names(receptor_expression)) {
          wr <- scale_expression_support_v3(receptor_expression[[r]])
        }
        lr_conf <- 1
        if (!is.null(lr_w) && r %in% names(lr_w)) {
          lr_conf <- max(as.numeric(lr_w[[r]]), 0)
        }
        tf_w <- as.numeric(map_w) * wr * lr_conf
        names(tf_w) <- names(map_w)
        tf_w <- tf_w[is.finite(tf_w) & abs(tf_w) > 0]
        tf_w <- tf_w[intersect(names(tf_w), genes)]
        if (length(tf_w) == 0) next
        tf_w <- top_k_named_weights_v3(tf_w, k = top_k_tfs, use_abs = TRUE)
        if (length(tf_w) == 0) next
        bridge_receptors_used <- union(bridge_receptors_used, r)
        bridge_tfs_used <- union(bridge_tfs_used, names(tf_w))
        tf_acc <- c(tf_acc, tf_w)
        names(tf_acc)[(length(tf_acc) - length(tf_w) + 1):length(tf_acc)] <- names(tf_w)
      }

      if (length(tf_acc) == 0) {
        notes <- c(notes, "ligand_receiver_tf_mapping_missing_grn_seed_degraded_to_zero")
      } else {
        tf_acc <- tapply(tf_acc, names(tf_acc), sum)
        tf_keep <- intersect(names(tf_acc), genes)
        if (length(tf_keep) == 0) {
          notes <- c(notes, "ligand_receiver_tf_map_no_tf_overlap")
        } else {
          w <- as.numeric(tf_acc[tf_keep])
          names(w) <- tf_keep
          w[is.na(w)] <- 0
          if (sum(abs(w)) > 0) {
            receptor_route <- w / sum(abs(w))
            bridge_entry_modes <- union(bridge_entry_modes, "receptor_mediated")
            notes <- c(notes, "ligand_seed_mapped_via_receptor_to_tf")
            notes <- c(notes, "ligand_seed_scaled_by_lr_and_receiver_expression")
          } else {
            notes <- c(notes, "ligand_receptor_tf_bridge_zero_after_weighting")
          }
        }
      }
    }

    target_map_w <- extract_receptor_tf_weights_v3(drug_target, receptor_to_tf_map)
    if (!is.null(target_map_w) && length(target_map_w) > 0) {
      target_map_w <- abs(target_map_w[
        !is.na(names(target_map_w)) & nzchar(names(target_map_w)) & is.finite(target_map_w)
      ])
      if (rt_conf_min > 0) {
        target_map_w <- target_map_w[abs(target_map_w) >= rt_conf_min]
      }
      target_map_w <- target_map_w[intersect(names(target_map_w), genes)]
      target_map_w <- top_k_named_weights_v3(target_map_w, k = top_k_tfs, use_abs = TRUE)
      if (length(target_map_w) > 0 && sum(abs(target_map_w)) > 0) {
        target_signaling_route <- target_map_w / sum(abs(target_map_w))
        bridge_tfs_used <- union(bridge_tfs_used, names(target_signaling_route))
        bridge_entry_modes <- union(bridge_entry_modes, "target_signaling")
        notes <- c(notes, "ligand_seed_mapped_via_target_signaling_to_tf")
      }
    }

    active_routes <- list(receptor_route, target_signaling_route)
    active_routes <- active_routes[vapply(active_routes, length, integer(1)) > 0]
    if (length(active_routes) == 0) {
      q_seed[] <- 0
      notes <- c(notes, "ligand_tf_bridge_zero_after_both_entries")
    } else {
      tf_acc <- unlist(active_routes, use.names = TRUE)
      tf_acc <- tapply(tf_acc, names(tf_acc), sum)
      tf_keep <- intersect(names(tf_acc), genes)
      w <- as.numeric(tf_acc[tf_keep])
      names(w) <- tf_keep
      w[is.na(w)] <- 0
      if (sum(abs(w)) > 0) {
        w <- w / sum(abs(w))
        q_seed[tf_keep] <- seed_value * w
        if (length(active_routes) == 2L) {
          notes <- c(notes, "ligand_seed_combined_two_entries_equal_mass")
        }
      } else {
        q_seed[] <- 0
        notes <- c(notes, "ligand_tf_bridge_zero_after_weighting")
      }
    }
  }

  q_seed_nonzero_idx <- names(q_seed)[abs(as.numeric(q_seed)) > 1e-12]
  relay_classes <- c("receptor", "ligand", "signaling")
  bridge_seed_nonzero <- if (target_class %in% relay_classes) length(q_seed_nonzero_idx) else 0L
  bridge_receptor_n_used <- if (target_class %in% relay_classes) length(unique(bridge_receptors_used)) else 0L
  bridge_tf_n <- if (target_class %in% relay_classes) length(unique(bridge_tfs_used)) else 0L
  bridge_tf_n_used <- if (target_class %in% relay_classes) {
    length(intersect(q_seed_nonzero_idx, unique(bridge_tfs_used)))
  } else {
    0L
  }

  list(
    delta = delta,
    q_seed = q_seed,
    target_class = target_class,
    seed_mode = paste0(target_class, "_aware_seed"),
    receptor_candidates = receptor_candidates,
    notes = unique(notes),
    bridge_seed_nonzero = as.integer(bridge_seed_nonzero),
    bridge_tf_n = as.integer(bridge_tf_n),
    bridge_receptor_n_used = as.integer(bridge_receptor_n_used),
    bridge_tf_n_used = as.integer(bridge_tf_n_used),
    bridge_receptors_used = unique(bridge_receptors_used),
    bridge_tfs_used = unique(bridge_tfs_used),
    bridge_entry_modes = unique(bridge_entry_modes)
  )
}


# ------------------------------------------------------------------------------
# Module 2b (v4-dev): perturbation-modality-aware seeds
# ------------------------------------------------------------------------------

SPARWALK_V4_MODES <- c("ligand_neutralization", "intracellular_inhibition", "receptor_inhibition", "legacy_v3")

normalize_perturbation_mode_v4 <- function(x) {
  x <- tolower(trimws(as.character(x %||% "")))
  alias <- c(ligand_neutralizing_antibody = "ligand_neutralization", ligand_antibody = "ligand_neutralization",
             intracellular = "intracellular_inhibition", signaling_inhibitor = "intracellular_inhibition",
             receptor_inhibitor = "receptor_inhibition", receptor = "receptor_inhibition", legacy = "legacy_v3")
  if (x %in% names(alias)) x <- alias[[x]]
  if (!nzchar(x)) stop("perturbation_mode is required: one of ", paste(SPARWALK_V4_MODES, collapse = ", "))
  if (!x %in% SPARWALK_V4_MODES) stop("Unknown perturbation_mode '", x, "'; use one of ", paste(SPARWALK_V4_MODES, collapse = ", "))
  x
}

target_class_for_mode_v4 <- function(mode, drug_target, target_class = NULL, explicit_class = FALSE) {
  if (identical(mode, "legacy_v3")) return(target_class)
  if (identical(mode, "ligand_neutralization")) return("ligand")
  if (identical(mode, "receptor_inhibition")) return("receptor")
  # intracellular_inhibition: treated as a signaling node unless the user explicitly declares a TF target
  if (isTRUE(explicit_class) && !is.null(target_class) && identical(tolower(target_class), "tf")) return("tf")
  "signaling"
}

parse_name_list_v4 <- function(x) {
  if (is.null(x) || length(x) == 0) return(character(0))
  x <- unlist(strsplit(paste(x, collapse = ","), "[,;]"))
  x <- trimws(x)
  unique(x[nzchar(x)])
}

# Mean ligand level among the k spatial neighbours of the spots occupied by each cell type
# (weighted by that cell type's deconvolution proportion). Used to scale receiver seeds for
# ligand-neutralizing antibodies: a receiver only loses signal if ligand was present nearby.
compute_neighbor_ligand_availability_v4 <- function(coords, prop_matrix, ligand_spot, k = 6) {
  g <- build_spatial_knn_graph_v3(coords, k = k, distance_weight = "binary")
  n <- nrow(coords)
  nb_sum <- tapply(ligand_spot[g$edge_j], g$edge_i, sum)
  nb_mean <- rep(0, n)
  nb_mean[as.integer(names(nb_sum))] <- as.numeric(nb_sum) / g$k
  prop <- as.matrix(prop_matrix)
  w <- colSums(prop)
  w[w <= 0] <- NA
  out <- as.numeric(crossprod(prop, nb_mean)) / w
  out[!is.finite(out)] <- 0
  stats::setNames(out, colnames(prop))
}

construct_modality_seed_v4 <- function(mode,
                                       drug_target,
                                       cell_type,
                                       gene_list,
                                       receptor_to_tf_map = NULL,
                                       ligand_receptor_db = NULL,
                                       expression = NULL,
                                       affected_cell_types = character(0),
                                       seed_tfs = character(0),
                                       ligand_availability = NULL,
                                       receptor_expr_min = 0.1,
                                       bridge_top_k_tfs = 3,
                                       bridge_receptor_tf_conf_min = 0,
                                       ligand_shortcut_route = TRUE,
                                       seed_value = -1) {
  genes <- unique(as.character(gene_list))
  q_seed <- stats::setNames(rep(0, length(genes)), genes)
  notes <- character(0)
  receptors_used <- character(0)
  strength <- 0
  top_k_tfs <- sanitize_top_k_v3(bridge_top_k_tfs, default_value = 3L)
  manual <- intersect(parse_name_list_v4(seed_tfs), genes)
  if (length(parse_name_list_v4(seed_tfs)) && !length(manual)) notes <- c(notes, "manual_seed_tfs_absent_from_cell_type_grn")
  expr_of <- function(g) { if (is.null(expression) || !g %in% names(expression)) return(0); v <- as.numeric(expression[[g]]); if (is.finite(v)) v else 0 }

  bridge_tfs_for <- function(entries) {
    acc <- numeric(0)
    for (r in names(entries)) {
      m <- extract_receptor_tf_weights_v3(r, receptor_to_tf_map)
      if (is.null(m) || !length(m)) next
      m <- abs(m[!is.na(names(m)) & nzchar(names(m)) & is.finite(m)])
      if (bridge_receptor_tf_conf_min > 0) m <- m[m >= bridge_receptor_tf_conf_min]
      m <- m[intersect(names(m), genes)]
      if (!length(m)) next
      m <- top_k_named_weights_v3(m, k = top_k_tfs, use_abs = TRUE)
      acc <- c(acc, m * entries[[r]])
    }
    if (!length(acc)) return(numeric(0))
    acc <- tapply(acc, names(acc), sum)
    stats::setNames(as.numeric(acc), names(acc))
  }
  tf_weights <- function(entries) {
    w <- if (length(manual)) stats::setNames(rep(1, length(manual)), manual) else bridge_tfs_for(entries)
    w <- w[is.finite(w) & w > 0]
    if (!length(w)) return(numeric(0))
    w / sum(w)
  }

  if (identical(mode, "intracellular_inhibition")) {
    if (!length(affected_cell_types)) stop("intracellular_inhibition requires affected_cell_types (e.g. 'Tumor cells')")
    if (!cell_type %in% affected_cell_types) {
      notes <- c(notes, "cell_type_not_directly_targeted_no_seed")
    } else {
      w <- tf_weights(stats::setNames(1, drug_target))
      if (length(w)) { strength <- 1; q_seed[names(w)] <- seed_value * w; notes <- c(notes, if (length(manual)) "manual_seed_tfs" else "bridge_signaling_to_tf") }
      else notes <- c(notes, "no_seed_tf_available")
    }
  } else if (identical(mode, "receptor_inhibition")) {
    if (length(affected_cell_types) && !cell_type %in% affected_cell_types) {
      notes <- c(notes, "cell_type_excluded_by_affected_cell_types")
    } else if (expr_of(drug_target) < receptor_expr_min) {
      notes <- c(notes, "receptor_not_expressed_no_seed")
    } else {
      strength <- scale_expression_support_v3(expr_of(drug_target))
      w <- tf_weights(stats::setNames(1, drug_target))
      if (length(w)) { receptors_used <- drug_target; q_seed[names(w)] <- seed_value * strength * w; notes <- c(notes, if (length(manual)) "manual_seed_tfs" else "bridge_receptor_to_tf") }
      else { strength <- 0; notes <- c(notes, "no_seed_tf_available") }
    }
  } else if (identical(mode, "ligand_neutralization")) {
    lr_w <- extract_ligand_receptor_weights_v3(drug_target, ligand_receptor_db)
    if (is.null(lr_w) || !length(lr_w)) {
      notes <- c(notes, "ligand_has_no_receptor_in_lr_db")
    } else {
      rexp <- vapply(names(lr_w), expr_of, numeric(1))
      keep <- rexp >= receptor_expr_min
      if (!any(keep)) {
        notes <- c(notes, "no_cognate_receptor_expressed_no_seed")
      } else {
        # receptor support s_r = LR weight x expression support of each expressed cognate receptor
        sr <- as.numeric(lr_w[keep]) * vapply(rexp[keep], scale_expression_support_v3, numeric(1))
        names(sr) <- names(lr_w)[keep]
        sr <- sr[is.finite(sr) & sr > 0]
        s_total <- sum(sr)
        avail <- if (is.null(ligand_availability)) 1 else if (cell_type %in% names(ligand_availability)) as.numeric(ligand_availability[[cell_type]]) else 0
        strength <- min(1, s_total) * avail
        if (length(manual)) {
          w <- tf_weights(sr)
          route_note <- "manual_seed_tfs"
        } else {
          # Route 1: from each expressed receptor, weighted by its own support s_r.
          acc <- numeric(0)
          for (r in names(sr)) {
            wr <- bridge_tfs_for(stats::setNames(1, r))
            if (length(wr)) { wr <- wr / sum(wr); acc <- c(acc, wr * sr[[r]]); receptors_used <- union(receptors_used, r) }
          }
          route1 <- length(acc) > 0
          # Route 2: ligand-rooted OmniPath shortcut paths (ligand -> kinase, receptor step implicit),
          # weighted by the total cognate-receptor support of this receiver cell.
          route2 <- FALSE
          if (isTRUE(ligand_shortcut_route)) {
            ws <- bridge_tfs_for(stats::setNames(1, drug_target))
            if (length(ws)) { acc <- c(acc, (ws / sum(ws)) * s_total); route2 <- TRUE }
          }
          w <- if (length(acc)) { a <- tapply(acc, names(acc), sum); a <- stats::setNames(as.numeric(a), names(a)); a <- a[a > 0]; a / sum(a) } else numeric(0)
          route_note <- paste0("routes:", paste(c(if (route1) "receptor", if (route2) "ligand_shortcut"), collapse = "+"))
        }
        if (length(w) && strength > 0) {
          q_seed[names(w)] <- seed_value * strength * w
          notes <- c(notes, "receiver_seed_scaled_by_receptor_support_x_neighbor_ligand", route_note)
        } else {
          strength <- 0
          notes <- c(notes, "receiver_seed_zero_no_tf_route")
        }
      }
    }
  }
  list(q_seed = q_seed, delta = stats::setNames(rep(0, length(genes)), genes), notes = unique(notes),
       seed_strength = strength, receptors_used = receptors_used,
       seed_tfs_used = names(q_seed)[abs(q_seed) > 1e-12])
}


# ------------------------------------------------------------------------------
# Module 3: perturbation propagation
# ------------------------------------------------------------------------------

# delta_E in v3 is an unsigned-network inhibitory influence score, not a
# measured expression shift. Inhibition seeds are non-positive, so valid
# unsigned propagation cannot produce positive delta_E values.
compute_perturbation_v3 <- function(w_mat,
                                    q_seed,
                                    alpha = 0.3,
                                    jitter = 1e-6) {
  if (!inherits(w_mat, "Matrix")) {
    w_mat <- as(w_mat, "dgCMatrix")
  }
  if (nrow(w_mat) != ncol(w_mat)) {
    stop("w_mat must be square.")
  }
  if (length(w_mat@x) && any(w_mat@x < -1e-12)) {
    stop("w_mat contains negative edges; unsigned influence propagation requires non-negative weights.")
  }
  if (alpha <= 0 || alpha >= 1) {
    stop("alpha must be in (0,1).")
  }
  genes <- rownames(w_mat)
  if (is.null(genes)) {
    stop("w_mat must have rownames.")
  }

  q <- rep(0, length(genes))
  names(q) <- genes
  if (!is.null(names(q_seed))) {
    ov <- intersect(names(q_seed), genes)
    q[ov] <- as.numeric(q_seed[ov])
  } else {
    if (length(q_seed) != length(q)) {
      stop("Unnamed q_seed must have same length as gene space.")
    }
    q <- as.numeric(q_seed)
    names(q) <- genes
  }
  if (any(q > 1e-12)) {
    stop("q_seed contains positive values; unsigned inhibition propagation requires non-positive seeds.")
  }

  I_mat <- Matrix::Diagonal(length(genes))
  A_mat <- I_mat - (1 - alpha) * w_mat
  b_vec <- alpha * q

  delta_E <- tryCatch(
    {
      ans <- solve(A_mat, b_vec)
      names(ans) <- genes
      ans
    },
    error = function(e) {
      A2 <- A_mat + jitter * Matrix::Diagonal(length(genes))
      ans <- solve(A2, b_vec)
      names(ans) <- genes
      ans
    }
  )
  if (any(delta_E > 1e-10)) {
    stop("Unsigned inhibition propagation produced a positive response; check GRN and seed inputs.")
  }
  delta_E[delta_E > 0] <- 0

  delta_E
}


# ------------------------------------------------------------------------------
# Module 4: map delta_E -> fold change -> perturbed abundance
# ------------------------------------------------------------------------------

map_deltaE_to_fold_change_v3 <- function(delta_E,
                                         E_base,
                                         beta = 0.6,
                                         tau = 0.3,
                                         fc_min = 0.2,
                                         fc_max = 5.0) {
  if (is.null(names(delta_E)) || is.null(names(E_base))) {
    stop("delta_E and E_base must be named vectors.")
  }

  genes <- union(names(E_base), names(delta_E))
  d <- stats::setNames(rep(0, length(genes)), genes)
  e <- stats::setNames(rep(0, length(genes)), genes)
  d[names(delta_E)] <- as.numeric(delta_E)
  if (any(d > 1e-10)) {
    stop("delta_E contains positive values in unsigned inhibition mode.")
  }
  d[d > 0] <- 0
  e[names(E_base)] <- as.numeric(E_base)

  beta_default <- sanitize_positive_v3(beta, default_value = 0.7)
  tau_default <- sanitize_positive_v3(tau, default_value = 2.0)
  d_clip_default <- pmax(pmin(d, tau_default), -tau_default)
  FC_default <- exp(beta_default * d_clip_default)
  FC_default <- pmax(pmin(FC_default, fc_max), fc_min)

  FC <- FC_default
  d_clip <- d_clip_default

  E_pert <- e * FC

  list(
    delta_E_clipped = d_clip,
    delta_E_clipped_default = d_clip_default,
    FC = FC,
    FC_default = FC_default,
    E_base = e,
    E_pert = E_pert,
    fc_mapping_mode = "default",
    beta_used = beta_default,
    tau_used = tau_default
  )
}


# ------------------------------------------------------------------------------
# Module 4b: direct target inhibition fallback (communication-layer degradation)
# ------------------------------------------------------------------------------

apply_direct_target_inhibition_v3 <- function(E_base,
                                              E_pert,
                                              FC,
                                              drug_target,
                                              target_class = c("tf", "receptor", "ligand", "signaling"),
                                              use_direct_inhibition = FALSE,
                                              direct_inhibition_mode = c("role_specific", "symmetric"),
                                              target_direct_inhibition_strength = 0.8,
                                              target_direct_min_fc = 0.01) {
  target_class <- match.arg(tolower(target_class), c("tf", "receptor", "ligand", "signaling"))
  direct_inhibition_mode <- match.arg(tolower(direct_inhibition_mode), c("role_specific", "symmetric"))

  out <- list(
    E_pert = E_pert,
    FC = FC,
    applied = FALSE,
    reason = "not_requested",
    target_fc = NA_real_,
    ligand_target_fc_override = NA_real_,
    receptor_target_fc_override = NA_real_
  )

  if (!isTRUE(use_direct_inhibition)) {
    out$reason <- "direct_inhibition_not_needed"
    return(out)
  }

  if (!target_class %in% c("receptor", "ligand")) {
    out$reason <- "target_class_not_applicable"
    return(out)
  }

  if (!drug_target %in% names(E_base)) {
    out$reason <- "target_not_in_expression_space"
    return(out)
  }

  gamma <- as.numeric(target_direct_inhibition_strength)
  if (!is.finite(gamma)) gamma <- 0.8
  gamma <- min(max(gamma, 0), 1)

  min_fc <- as.numeric(target_direct_min_fc)
  if (!is.finite(min_fc)) min_fc <- 0.01
  min_fc <- min(max(min_fc, 0), 1)

  target_fc <- max(1 - gamma, min_fc)
  out$E_pert[drug_target] <- E_base[drug_target] * target_fc
  out$FC[drug_target] <- target_fc
  out$applied <- TRUE
  out$reason <- paste0("direct_", target_class, "_abundance_inhibition")
  out$target_fc <- target_fc

  if (direct_inhibition_mode == "symmetric") {
    out$ligand_target_fc_override <- target_fc
    out$receptor_target_fc_override <- target_fc
    out$reason <- paste0(out$reason, "_symmetric")
  } else if (target_class == "receptor") {
    # receptor target: only receiver-side receptor abundance should be directly suppressed
    out$ligand_target_fc_override <- 1
    out$receptor_target_fc_override <- target_fc
  } else if (target_class == "ligand") {
    # ligand target: only sender-side ligand abundance should be directly suppressed
    out$ligand_target_fc_override <- target_fc
    out$receptor_target_fc_override <- 1
  }

  out
}

resolve_propagation_threshold_v3 <- function(propagation_thresholds, target_class) {
  if (is.null(propagation_thresholds)) stop("propagation_thresholds are required for formal axis selection")
  thresholds <- if (is.character(propagation_thresholds) && length(propagation_thresholds) == 1L) {
    path <- path.expand(propagation_thresholds)
    if (!file.exists(path)) stop("propagation threshold file not found: ", path)
    utils::read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    propagation_thresholds
  }
  threshold_source_class <- target_class
  if (is.numeric(thresholds) && !is.null(names(thresholds))) {
    threshold_class <- target_class
    if (target_class == "signaling" && is.null(thresholds[[target_class]])) {
      threshold_class <- "tf"
      threshold_source_class <- "tf"
    }
    value <- as.numeric(thresholds[[threshold_class]])
  } else {
    if (!is.data.frame(thresholds) || !all(c("target_class", "threshold") %in% colnames(thresholds))) {
      stop("propagation_thresholds must be a named numeric vector or a table with target_class/threshold columns")
    }
    if (!"propagation_model" %in% colnames(thresholds) ||
        any(as.character(thresholds$propagation_model) != "unsigned_influence")) {
      stop("propagation threshold table is not calibrated for unsigned_influence propagation")
    }
    threshold_class <- target_class
    hit <- thresholds[tolower(trimws(thresholds$target_class)) == threshold_class, , drop = FALSE]
    if (nrow(hit) == 0L && target_class == "signaling") {
      threshold_class <- "tf"
      threshold_source_class <- "tf"
      hit <- thresholds[tolower(trimws(thresholds$target_class)) == threshold_class, , drop = FALSE]
      message("signaling target uses the calibrated TF propagation threshold")
    }
    if (nrow(hit) != 1L) stop("expected exactly one propagation threshold for target class: ", target_class)
    value <- as.numeric(hit$threshold[[1]])
  }
  if (!is.finite(value) || value < 0) stop("invalid propagation threshold for target class: ", target_class)
  attr(value, "threshold_source_class") <- threshold_source_class
  value
}

qualify_formal_axes_v3 <- function(axes_set,
                                    target_class,
                                    propagation_thresholds,
                                    grn_null_summary,
                                    grn_null_fdr = 0.05) {
  target_class <- match.arg(tolower(target_class), c("tf", "receptor", "ligand", "signaling"))
  if (!is.data.frame(axes_set) || !nrow(axes_set)) return(axes_set)
  if (!all(c("axis_id", "axis_source", "axis_effect_score") %in% colnames(axes_set))) {
    stop("axes_set lacks axis_id, axis_source, or axis_effect_score")
  }
  if (!is.data.frame(grn_null_summary) ||
      !all(c("axis_id", "empirical_p", "grn_null_fdr") %in% colnames(grn_null_summary))) {
    stop("grn_null_summary must contain axis_id, empirical_p, and grn_null_fdr")
  }
  fdr_cutoff <- as.numeric(grn_null_fdr)
  if (!is.finite(fdr_cutoff) || fdr_cutoff <= 0 || fdr_cutoff >= 1) stop("grn_null_fdr must be in (0,1)")
  threshold <- resolve_propagation_threshold_v3(propagation_thresholds, target_class)
  stale_qualification_cols <- c(
    "null_mean", "null_sd", "null_z", "empirical_p", "grn_null_fdr",
    "effect_threshold", "observed_effect", "effect_qualified", "formal_axis",
    "filter_status", "filter_reason"
  )
  axes_set <- axes_set[, setdiff(colnames(axes_set), stale_qualification_cols), drop = FALSE]
  out <- dplyr::left_join(axes_set, grn_null_summary, by = "axis_id")
  direct <- out$axis_source %in% c("target_direct", "target_and_propagated")
  out$effect_threshold <- threshold
  out$observed_effect <- as.numeric(out$axis_effect_score)
  out$effect_qualified <- is.finite(out$observed_effect) & out$observed_effect >= threshold
  out$formal_axis <- direct | (out$effect_qualified & is.finite(out$grn_null_fdr) & out$grn_null_fdr < fdr_cutoff)
  out$filter_status <- ifelse(
    direct,
    "direct_not_tested",
    ifelse(!out$effect_qualified, "below_effect_threshold",
           ifelse(!is.finite(out$grn_null_fdr), "grn_null_missing",
                  ifelse(out$grn_null_fdr < fdr_cutoff, "grn_null_fdr_passed", "grn_null_fdr_failed")))
  )
  out$filter_reason <- out$filter_status
  out
}

compute_grn_null_axis_summary_v3 <- function(axes_set,
                                             grn_list_v3,
                                             seed_list,
                                             E_base_mat,
                                             drug_target,
                                             target_class,
                                             alpha,
                                             beta,
                                             tau,
                                             direct_inhibition_mode,
                                             target_direct_inhibition_strength,
                                             target_direct_min_fc,
                                             replicates = 2000L,
                                             random_seed = 20260711L,
                                             cores = 1L,
                                             swap_multiplier = 2L) {
  if (!exists("rewire_unsigned_grn_v3", mode = "function") ||
      !exists("summarize_grn_null_v3", mode = "function") ||
      !exists("compute_perturbation_iterative_v3", mode = "function")) {
    stop("GRN topology-null functions are unavailable; source propagation_null_v3.R before the formal run")
  }
  replicates <- as.integer(replicates)
  if (!is.finite(replicates) || replicates < 1L) stop("grn_null_replicates must be at least 1")
  cell_types <- intersect(colnames(E_base_mat), intersect(names(grn_list_v3), names(seed_list)))
  if (!length(cell_types)) stop("no shared cell types for GRN topology null")
  cores <- max(1L, min(as.integer(cores), replicates))
  swap_multiplier <- max(1L, as.integer(swap_multiplier))
  one_replicate <- function(b) {
    perturbed <- matrix(0, nrow = nrow(E_base_mat), ncol = length(cell_types),
                        dimnames = list(rownames(E_base_mat), cell_types))
    for (ct_i in seq_along(cell_types)) {
      ct <- cell_types[[ct_i]]
      W_null <- rewire_unsigned_grn_v3(
        grn_list_v3[[ct]],
        seed = as.integer(random_seed) + (b - 1L) * length(cell_types) + ct_i - 1L,
        niter_multiplier = swap_multiplier
      )
      response <- compute_perturbation_iterative_v3(W_null, seed_list[[ct]], alpha = alpha)
      response_full <- stats::setNames(rep(0, nrow(E_base_mat)), rownames(E_base_mat))
      overlap <- intersect(names(response), names(response_full))
      response_full[overlap] <- as.numeric(response[overlap])
      mapped <- map_deltaE_to_fold_change_v3(response_full, E_base_mat[, ct], beta = beta, tau = tau)
      direct <- apply_direct_target_inhibition_v3(
        E_base = E_base_mat[, ct], E_pert = mapped$E_pert, FC = mapped$FC,
        drug_target = drug_target, target_class = target_class,
        use_direct_inhibition = target_class %in% c("receptor", "ligand"),
        direct_inhibition_mode = direct_inhibition_mode,
        target_direct_inhibition_strength = target_direct_inhibition_strength,
        target_direct_min_fc = target_direct_min_fc
      )
      perturbed[, ct] <- direct$E_pert
    }
    calc_axis_effect_metrics_v3(
      axes_set, E_base_mat[, cell_types, drop = FALSE], perturbed
    )$axis_max_abs_log_fc
  }
  null_list <- if (cores > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(replicates), one_replicate, mc.cores = cores, mc.set.seed = FALSE)
  } else {
    lapply(seq_len(replicates), one_replicate)
  }
  failed <- vapply(null_list, inherits, logical(1), what = "try-error")
  if (any(failed)) stop("GRN topology-null worker failed: ", as.character(null_list[[which(failed)[[1]]]]))
  null_effect <- do.call(cbind, null_list)
  rownames(null_effect) <- axes_set$axis_id
  colnames(null_effect) <- paste0("null_", seq_len(replicates))
  summary <- summarize_grn_null_v3(as.numeric(axes_set$axis_effect_score), null_effect)
  tested <- !axes_set$axis_source %in% c("target_direct", "target_and_propagated")
  adjusted <- rep(NA_real_, nrow(axes_set))
  adjusted[tested] <- stats::p.adjust(summary$empirical_p[tested], method = "BH")
  data.frame(
    axis_id = axes_set$axis_id,
    null_mean = summary$null_mean,
    null_sd = summary$null_sd,
    null_z = summary$null_z,
    empirical_p = summary$empirical_p,
    grn_null_fdr = adjusted,
    stringsAsFactors = FALSE
  )
}

compute_grn_null_score_summary_v3 <- function(axes_set,
                                              observed_score,
                                              score_operator,
                                              grn_list_v3,
                                              seed_list,
                                              E_base_mat,
                                              drug_target,
                                              target_class,
                                              alpha,
                                              beta,
                                              tau,
                                              direct_inhibition_mode,
                                              target_direct_inhibition_strength,
                                              target_direct_min_fc,
                                              replicates = 2000L,
                                              random_seed = 20260711L,
                                              cores = 1L,
                                              swap_multiplier = 2L) {
  if (!exists("rewire_unsigned_grn_v3", mode = "function") ||
      !exists("compute_perturbation_iterative_v3", mode = "function")) {
    stop("GRN topology-null functions are unavailable; source propagation_null_v3.R")
  }
  target_class <- match.arg(tolower(target_class), c("tf", "receptor", "ligand", "signaling"))
  if (!inherits(score_operator$coefficients, "Matrix")) stop("score_operator coefficients are missing")
  if (!identical(rownames(score_operator$coefficients), as.character(axes_set$axis_id))) {
    stop("score_operator axis order does not match axes_set")
  }
  observed <- stats::setNames(rep(0, nrow(axes_set)), axes_set$axis_id)
  if (!is.null(names(observed_score))) {
    hit <- intersect(names(observed_score), names(observed))
    observed[hit] <- as.numeric(observed_score[hit])
  } else if (length(observed_score) == nrow(axes_set)) {
    observed[] <- as.numeric(observed_score)
  } else {
    stop("observed_score must be named by axis_id or match axes_set length")
  }
  observed[!is.finite(observed) | observed < 0] <- 0
  replicates <- as.integer(replicates)
  if (!is.finite(replicates) || replicates < 1L) stop("score null replicates must be at least 1")
  cell_types <- intersect(colnames(E_base_mat), intersect(names(grn_list_v3), names(seed_list)))
  if (!length(cell_types)) stop("no shared cell types for score-level topology null")
  cores <- max(1L, min(as.integer(cores), replicates))
  swap_multiplier <- max(1L, as.integer(swap_multiplier))
  all_genes <- rownames(E_base_mat)

  one_replicate <- function(b) {
    fc_mat <- matrix(1, nrow = length(all_genes), ncol = length(cell_types),
                     dimnames = list(all_genes, cell_types))
    direct_info <- vector("list", length(cell_types))
    names(direct_info) <- cell_types
    for (ct_i in seq_along(cell_types)) {
      ct <- cell_types[[ct_i]]
      W_null <- rewire_unsigned_grn_v3(
        grn_list_v3[[ct]],
        seed = as.integer(random_seed) + (b - 1L) * length(cell_types) + ct_i - 1L,
        niter_multiplier = swap_multiplier
      )
      response <- compute_perturbation_iterative_v3(W_null, seed_list[[ct]], alpha = alpha)
      response_full <- stats::setNames(rep(0, length(all_genes)), all_genes)
      overlap <- intersect(names(response), all_genes)
      response_full[overlap] <- as.numeric(response[overlap])
      mapped <- map_deltaE_to_fold_change_v3(response_full, E_base_mat[, ct], beta = beta, tau = tau)
      direct <- apply_direct_target_inhibition_v3(
        E_base = E_base_mat[, ct],
        E_pert = mapped$E_pert,
        FC = mapped$FC,
        drug_target = drug_target,
        target_class = target_class,
        use_direct_inhibition = target_class %in% c("receptor", "ligand"),
        direct_inhibition_mode = direct_inhibition_mode,
        target_direct_inhibition_strength = target_direct_inhibition_strength,
        target_direct_min_fc = target_direct_min_fc
      )
      fc_mat[, ct] <- direct$FC
      direct_info[[ct]] <- direct
    }
    ligand_fc_mat <- fc_mat
    receptor_fc_mat <- fc_mat
    if (drug_target %in% rownames(fc_mat)) {
      for (ct in cell_types) {
        direct <- direct_info[[ct]]
        if (isTRUE(direct$applied) && target_class == "receptor") {
          ligand_fc_mat[drug_target, ct] <- direct$ligand_target_fc_override
        }
        if (isTRUE(direct$applied) && target_class == "ligand") {
          receptor_fc_mat[drug_target, ct] <- direct$receptor_target_fc_override
        }
      }
    }
    score_from_linear_operator_v3(score_operator, ligand_fc_mat, receptor_fc_mat)
  }

  null_list <- if (cores > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(replicates), one_replicate, mc.cores = cores, mc.set.seed = FALSE)
  } else {
    lapply(seq_len(replicates), one_replicate)
  }
  failed <- vapply(null_list, inherits, logical(1), what = "try-error")
  if (any(failed)) stop("score-level topology-null worker failed: ", as.character(null_list[[which(failed)[[1]]]]))
  null_score <- do.call(cbind, null_list)
  rownames(null_score) <- axes_set$axis_id
  colnames(null_score) <- paste0("null_", seq_len(replicates))
  summary <- summarize_grn_null_v3(as.numeric(observed), null_score)
  tested <- !axes_set$axis_source %in% c("target_direct", "target_and_propagated") &
    score_operator$computable & observed > 0
  adjusted <- rep(NA_real_, nrow(axes_set))
  adjusted[tested] <- stats::p.adjust(summary$empirical_p[tested], method = "BH")
  data.frame(
    axis_id = axes_set$axis_id,
    axis_source = axes_set$axis_source,
    observed_score = as.numeric(observed),
    score_null_mean = summary$null_mean,
    score_null_sd = summary$null_sd,
    score_null_z = summary$null_z,
    empirical_p = summary$empirical_p,
    score_null_fdr = adjusted,
    score_null_tested = tested,
    score_null_method = "degree_preserving_grn_topology_null",
    score_linearization = score_operator$linearization,
    stringsAsFactors = FALSE
  )
}

qualify_formal_axes_score_v3 <- function(axes_set, score_null_summary, score_null_fdr = 0.05) {
  if (!is.data.frame(axes_set) || !nrow(axes_set)) return(axes_set)
  required <- c("axis_id", "axis_source", "observed_score", "empirical_p", "score_null_fdr", "score_null_tested")
  if (!is.data.frame(score_null_summary) || !all(required %in% colnames(score_null_summary))) {
    stop("score_null_summary lacks required score-level null columns")
  }
  cutoff <- as.numeric(score_null_fdr)
  if (!is.finite(cutoff) || cutoff <= 0 || cutoff >= 1) stop("score_null_fdr must be in (0,1)")
  stale <- c(
    "observed_score", "score_null_mean", "score_null_sd", "score_null_z",
    "empirical_p", "score_null_fdr", "score_null_tested", "score_null_method",
    "score_linearization", "formal_axis", "filter_status", "filter_reason"
  )
  out <- axes_set[, setdiff(colnames(axes_set), stale), drop = FALSE]
  out <- dplyr::left_join(out, score_null_summary, by = c("axis_id", "axis_source"))
  direct <- out$axis_source %in% c("target_direct", "target_and_propagated")
  out$formal_axis <- direct | (
    out$score_null_tested %in% TRUE & is.finite(out$score_null_fdr) & out$score_null_fdr < cutoff
  )
  out$filter_status <- ifelse(
    direct,
    "direct_not_tested",
    ifelse(!(out$score_null_tested %in% TRUE), "score_null_not_tested",
           ifelse(!is.finite(out$score_null_fdr), "score_null_missing",
                  ifelse(out$score_null_fdr < cutoff, "score_null_fdr_passed", "score_null_fdr_failed")))
  )
  out$filter_reason <- out$filter_status
  out
}


# ------------------------------------------------------------------------------
# Module 5: propagated dynamic LR axes A(t)
# ------------------------------------------------------------------------------

standardize_lr_database_v3 <- function(lr_df, return_details = FALSE) {
  if (is.null(lr_df) || nrow(lr_df) == 0) {
    stop("LR database is empty.")
  }

  lig_col <- pick_first_col_v3(lr_df, c(
    "ligand", "source", "source_genesymbol",
    "genesymbol_intercell_source", "from"
  ))
  rec_col <- pick_first_col_v3(lr_df, c(
    "receptor", "target", "target_genesymbol",
    "genesymbol_intercell_target", "to"
  ))
  lig_sub_col <- pick_first_col_v3(lr_df, c(
    "ligand_subunits", "ligand_genes", "ligand_complex",
    "LIGAND_SUBUNITS", "LIGAND_COMPLEX"
  ))
  rec_sub_col <- pick_first_col_v3(lr_df, c(
    "receptor_subunits", "receptor_genes", "receptor_complex",
    "RECEPTOR_SUBUNITS", "RECEPTOR_COMPLEX"
  ))
  wt_col <- pick_first_col_v3(lr_df, c("weight", "score", "confidence"))
  source_col <- pick_first_col_v3(lr_df, c("source_db", "DATABASE", "database", "resource", "sources"))
  support_col <- pick_first_col_v3(lr_df, c("support_count", "N_DB", "n_db", "evidence_count", "pmid_count"))
  complex_col <- pick_first_col_v3(lr_df, c("is_complex", "complex", "is_complex_lri"))
  pathway_col <- pick_first_col_v3(lr_df, c("pathway_family", "FAMILY", "family", "pathway"))

  if (is.null(lig_col) || is.null(rec_col)) {
    stop("LR database must contain ligand/receptor columns.")
  }

  ligand_sub_raw <- if (!is.null(lig_sub_col)) lr_df[[lig_sub_col]] else lr_df[[lig_col]]
  receptor_sub_raw <- if (!is.null(rec_sub_col)) lr_df[[rec_sub_col]] else lr_df[[rec_col]]
  ligand_subunits <- vapply(ligand_sub_raw, function(x) {
    paste(split_lr_subunits_v3(x, split_underscore = is.null(lig_sub_col)), collapse = "|")
  }, character(1))
  receptor_subunits <- vapply(receptor_sub_raw, function(x) {
    paste(split_lr_subunits_v3(x, split_underscore = is.null(rec_sub_col)), collapse = "|")
  }, character(1))

  out <- data.frame(
    ligand = mapply(clean_lr_display_v3, lr_df[[lig_col]], ligand_subunits, USE.NAMES = FALSE),
    receptor = mapply(clean_lr_display_v3, lr_df[[rec_col]], receptor_subunits, USE.NAMES = FALSE),
    ligand_subunits = ligand_subunits,
    receptor_subunits = receptor_subunits,
    stringsAsFactors = FALSE
  )
  if (!is.null(wt_col)) {
    out$weight <- as.numeric(lr_df[[wt_col]])
    out$weight[is.na(out$weight)] <- 1
  } else {
    out$weight <- 1
  }
  out$source_db <- if (!is.null(source_col)) as.character(lr_df[[source_col]]) else "unknown"
  out$source_db[is.na(out$source_db) | !nzchar(out$source_db)] <- "unknown"
  out$support_count <- if (!is.null(support_col)) suppressWarnings(as.numeric(lr_df[[support_col]])) else NA_real_
  missing_support <- !is.finite(out$support_count)
  if (any(missing_support)) {
    inferred_support <- vapply(strsplit(out$source_db, ";", fixed = TRUE), function(x) length(unique(x[nzchar(x)])), integer(1))
    out$support_count[missing_support] <- inferred_support[missing_support]
  }
  out$pathway_family <- if (!is.null(pathway_col)) as.character(lr_df[[pathway_col]]) else ""
  out$pathway_family[is.na(out$pathway_family)] <- ""
  inferred_complex <- vapply(strsplit(out$ligand_subunits, "|", fixed = TRUE), length, integer(1)) > 1 |
    vapply(strsplit(out$receptor_subunits, "|", fixed = TRUE), length, integer(1)) > 1
  out$is_complex <- if (!is.null(complex_col)) {
    to_bool_v3(lr_df[[complex_col]]) | inferred_complex
  } else {
    inferred_complex
  }
  out_clean <- out %>%
    dplyr::filter(
      !is.na(ligand), !is.na(receptor),
      nzchar(ligand), nzchar(receptor),
      nzchar(ligand_subunits), nzchar(receptor_subunits)
    )

  out_final <- out_clean %>%
    dplyr::group_by(ligand, receptor, ligand_subunits, receptor_subunits) %>%
    dplyr::summarise(
      weight = mean(weight),
      source_db = paste(sort(unique(unlist(strsplit(source_db, ";", fixed = TRUE)))), collapse = ";"),
      support_count = max(support_count, na.rm = TRUE),
      is_complex = any(is_complex),
      pathway_family = paste(sort(unique(pathway_family[nzchar(pathway_family)])), collapse = ";"),
      .groups = "drop"
    )
  out_final$support_count[!is.finite(out_final$support_count)] <- 1
  out_final$pathway_family[is.na(out_final$pathway_family)] <- ""

  if (!isTRUE(return_details)) {
    return(out_final)
  }

  stats <- list(
    n_raw = nrow(lr_df),
    n_clean = nrow(out_clean),
    n_unique = nrow(out_final),
    n_filtered = nrow(out_final),
    ligand_n = length(unique(out_final$ligand)),
    receptor_n = length(unique(out_final$receptor)),
    complex_lri_n = sum(out_final$is_complex %in% TRUE),
    source_db_n = length(unique(unlist(strsplit(out_final$source_db, ";", fixed = TRUE))))
  )
  list(table = out_final, stats = stats)
}

make_lr_db_diagnostics_v3 <- function(source,
                                      n_raw,
                                      n_unique,
                                      n_filtered,
                                      ligand_n,
                                      receptor_n,
                                      complex_lri_n = 0,
                                      source_db_n = 0,
                                      used_fallback = FALSE,
                                      note = "") {
  list(
    source = as.character(source %||% "unknown"),
    n_raw = as.integer(n_raw),
    n_unique = as.integer(n_unique),
    n_filtered = as.integer(n_filtered),
    ligand_n = as.integer(ligand_n),
    receptor_n = as.integer(receptor_n),
    complex_lri_n = as.integer(complex_lri_n %||% 0),
    source_db_n = as.integer(source_db_n %||% 0),
    used_fallback = isTRUE(used_fallback),
    note = as.character(note %||% "")
  )
}

attach_lr_db_metadata_v3 <- function(lr_db, diagnostics) {
  attr(lr_db, "source") <- diagnostics$source
  attr(lr_db, "lr_diagnostics") <- diagnostics
  lr_db
}

get_lr_db_diagnostics_v3 <- function(lr_db) {
  diag <- attr(lr_db, "lr_diagnostics")
  if (is.null(diag)) {
    diag <- make_lr_db_diagnostics_v3(
      source = attr(lr_db, "source") %||% "unknown",
      n_raw = nrow(lr_db),
      n_unique = nrow(dplyr::distinct(lr_db, ligand, receptor)),
      n_filtered = nrow(lr_db),
      ligand_n = length(unique(lr_db$ligand)),
      receptor_n = length(unique(lr_db$receptor)),
      complex_lri_n = if ("is_complex" %in% colnames(lr_db)) sum(lr_db$is_complex %in% TRUE) else 0,
      source_db_n = if ("source_db" %in% colnames(lr_db)) length(unique(unlist(strsplit(lr_db$source_db, ";", fixed = TRUE)))) else 0,
      used_fallback = FALSE,
      note = "diagnostics_reconstructed_from_lr_table"
    )
  }
  data.frame(
    source = as.character(diag$source %||% "unknown"),
    lr_db_n_raw = as.integer(diag$n_raw %||% nrow(lr_db)),
    lr_db_n_unique = as.integer(diag$n_unique %||% nrow(dplyr::distinct(lr_db, ligand, receptor))),
    lr_db_n_filtered = as.integer(diag$n_filtered %||% nrow(lr_db)),
    ligand_n = as.integer(diag$ligand_n %||% length(unique(lr_db$ligand))),
    receptor_n = as.integer(diag$receptor_n %||% length(unique(lr_db$receptor))),
    complex_lri_n = as.integer(diag$complex_lri_n %||% 0),
    source_db_n = as.integer(diag$source_db_n %||% 0),
    used_fallback = isTRUE(diag$used_fallback),
    note = as.character(diag$note %||% ""),
    stringsAsFactors = FALSE
  )
}

load_lr_database_v3 <- function(lr_database = NULL,
                                fallback_ligand = NULL,
                                fallback_receptor = NULL) {
  if (is.data.frame(lr_database)) {
    std <- standardize_lr_database_v3(lr_database, return_details = TRUE)
    diag <- make_lr_db_diagnostics_v3(
      source = "data.frame_argument",
      n_raw = std$stats$n_raw,
      n_unique = std$stats$n_unique,
      n_filtered = std$stats$n_filtered,
      ligand_n = std$stats$ligand_n,
      receptor_n = std$stats$receptor_n,
      complex_lri_n = std$stats$complex_lri_n,
      source_db_n = std$stats$source_db_n,
      used_fallback = FALSE
    )
    return(attach_lr_db_metadata_v3(std$table, diag))
  }

  explicit_candidate_files <- character(0)
  if (is.character(lr_database) && length(lr_database) == 1 && nzchar(lr_database)) {
    explicit_candidate_files <- c(explicit_candidate_files, lr_database)
  }
  explicit_candidate_files <- c(
    explicit_candidate_files,
    Sys.getenv("SPARWALK_LR_DB", unset = "")
  )
  explicit_candidate_files <- unique(Filter(nzchar, explicit_candidate_files))
  candidate_files <- if (length(explicit_candidate_files) > 0) {
    explicit_candidate_files
  } else {
    c(
      "./prior_db/lr_union_v3.tsv",
      "~/ST-MIRank/prior_db/lr_union_v3.tsv"
    )
  }
  candidate_files <- unique(Filter(nzchar, candidate_files))

  for (f in candidate_files) {
    f2 <- path.expand(f)
    if (!file.exists(f2)) next
    df <- tryCatch(
      {
        if (grepl("\\.csv$", f2, ignore.case = TRUE)) {
          utils::read.csv(f2, stringsAsFactors = FALSE, check.names = FALSE)
        } else {
          utils::read.delim(f2, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
        }
      },
      error = function(e) NULL
    )
    if (!is.null(df) && nrow(df) > 0) {
      std <- standardize_lr_database_v3(df, return_details = TRUE)
      if (nrow(std$table) == 0) next
      diag <- make_lr_db_diagnostics_v3(
        source = f2,
        n_raw = std$stats$n_raw,
        n_unique = std$stats$n_unique,
        n_filtered = std$stats$n_filtered,
        ligand_n = std$stats$ligand_n,
        receptor_n = std$stats$receptor_n,
        complex_lri_n = std$stats$complex_lri_n,
        source_db_n = std$stats$source_db_n,
        used_fallback = FALSE
      )
      return(attach_lr_db_metadata_v3(std$table, diag))
    }
  }

  if (length(explicit_candidate_files) > 0) {
    stop(
      "No usable LR database found at the explicitly configured path(s): ",
      paste(explicit_candidate_files, collapse = ", ")
    )
  }

  stop(
    "No curated LR union found. Run build_curated_lr_union_v3.R ",
    "or set SPARWALK_LR_DB explicitly."
  )
}


build_target_related_axes_v3 <- function(drug_target,
                                         target_class = c("tf", "receptor", "ligand", "signaling"),
                                         delta_E_list,
                                         ligand_receptor_db,
                                         FC_list = NULL,
                                         delta_quantile = 0.9,
                                         fc_log_threshold = 0.2,
                                         max_axes = 600,
                                         bridge_nodes = NULL,
                                         bridge_edges = NULL,
                                         axis_expand_fc_min = 0.01,
                                         axis_expand_deltaE_min = 0.01,
                                         axis_expand_max_per_target = 200,
                                         axis_require_family_match = FALSE,
                                         allow_fallback_head = FALSE,
                                         E_base_mat = NULL) {
  target_class <- match.arg(tolower(target_class), c("tf", "receptor", "ligand", "signaling"))
  lr_db <- standardize_lr_database_v3(ligand_receptor_db)
  lr_genes <- unique(c(
    unlist(strsplit(lr_db$ligand_subunits, "|", fixed = TRUE), use.names = FALSE),
    unlist(strsplit(lr_db$receptor_subunits, "|", fixed = TRUE), use.names = FALSE)
  ))
  lr_genes <- lr_genes[nzchar(lr_genes)]

  delta_max <- stats::setNames(rep(0, length(lr_genes)), lr_genes)
  fc_log_max <- stats::setNames(rep(0, length(lr_genes)), lr_genes)

  for (ct in names(delta_E_list)) {
    de <- delta_E_list[[ct]]
    if (is.null(names(de))) next
    keep <- intersect(names(de), lr_genes)
    if (length(keep) == 0) next
    v <- abs(as.numeric(de[keep]))
    v[!is.finite(v)] <- 0
    delta_max[keep] <- pmax(delta_max[keep], v)
  }
  if (!is.null(FC_list)) {
    for (ct in names(FC_list)) {
      fc <- FC_list[[ct]]
      if (is.null(names(fc))) next
      keep <- intersect(names(fc), lr_genes)
      if (length(keep) == 0) next
      v <- abs(log(pmax(as.numeric(fc[keep]), 1e-8)))
      v[!is.finite(v)] <- 0
      fc_log_max[keep] <- pmax(fc_log_max[keep], v)
    }
  }

  # Collect measurable LR-gene responses before the propagated-axis effect
  # prefilter and formal topology-null qualification.
  affected <- names(delta_max)[delta_max > 1e-12 | fc_log_max > 1e-12]

  core <- lr_db[0, , drop = FALSE]
  if (target_class == "receptor") {
    core <- lr_db[axis_side_has_gene_v3(lr_db$receptor_subunits, drug_target), , drop = FALSE]
  } else if (target_class == "ligand") {
    core <- lr_db[axis_side_has_gene_v3(lr_db$ligand_subunits, drug_target), , drop = FALSE]
  }
  if (nrow(core) > 0) core$axis_source <- "target_direct"

  ext <- lr_db[
    axis_side_intersects_v3(lr_db$ligand_subunits, affected) |
      axis_side_intersects_v3(lr_db$receptor_subunits, affected),
    ,
    drop = FALSE
  ]
  if (nrow(ext) > 0) ext$axis_source <- "propagated"

  E_pert_mat <- NULL
  if (!is.null(E_base_mat) && !is.null(FC_list)) {
    common_ct <- intersect(colnames(E_base_mat), names(FC_list))
    if (length(common_ct)) {
      fc_mat_effect <- matrix(1, nrow = nrow(E_base_mat), ncol = length(common_ct),
                              dimnames = list(rownames(E_base_mat), common_ct))
      for (ct in common_ct) {
        keep <- intersect(rownames(fc_mat_effect), names(FC_list[[ct]]))
        fc_mat_effect[keep, ct] <- as.numeric(FC_list[[ct]][keep])
      }
      E_pert_mat <- E_base_mat[, common_ct, drop = FALSE] * fc_mat_effect
    }
  }

  target_families <- character(0)
  if (target_class %in% c("receptor", "ligand") && nrow(ext) > 0) {
    bridge_nodes_for_axis <- bridge_nodes
    if (!is.null(bridge_nodes_for_axis) &&
      is.data.frame(bridge_nodes_for_axis) &&
      nrow(bridge_nodes_for_axis) > 0 &&
      "node_type" %in% colnames(bridge_nodes_for_axis)) {
      keep_lr <- tolower(trimws(as.character(bridge_nodes_for_axis$node_type))) %in% c("ligand", "receptor")
      bridge_nodes_for_axis <- bridge_nodes_for_axis[keep_lr, , drop = FALSE]
    }
    gene_family_lookup <- build_gene_family_lookup_v3(
      bridge_nodes = bridge_nodes_for_axis,
      bridge_edges = NULL
    )
    target_families <- lookup_gene_families_v3(drug_target, gene_family_lookup)

    ext$contains_target <- if (target_class == "receptor") {
      axis_side_has_gene_v3(ext$receptor_subunits, drug_target)
    } else {
      axis_side_has_gene_v3(ext$ligand_subunits, drug_target)
    }
    ext$family_match <- mapply(
      axis_matches_target_family_v3,
      ligand = ext$ligand,
      receptor = ext$receptor,
      MoreArgs = list(
        target_families = target_families,
        gene_family_lookup = gene_family_lookup
      )
    )
    ext$ligand_delta <- axis_side_named_stat_v3(ext$ligand_subunits, delta_max, stat = "max")
    ext$receptor_delta <- axis_side_named_stat_v3(ext$receptor_subunits, delta_max, stat = "max")
    ext$ligand_fc <- axis_side_named_stat_v3(ext$ligand_subunits, fc_log_max, stat = "max")
    ext$receptor_fc <- axis_side_named_stat_v3(ext$receptor_subunits, fc_log_max, stat = "max")
    if (!is.null(E_pert_mat)) {
      ext <- cbind(ext, calc_axis_effect_metrics_v3(ext, E_base_mat[, colnames(E_pert_mat), drop = FALSE], E_pert_mat))
    }
    effect_pass <- if ("axis_max_abs_log_fc" %in% colnames(ext)) {
      ext$axis_max_abs_log_fc >= axis_expand_fc_min
    } else {
      pmax(ext$ligand_fc, ext$receptor_fc) >= axis_expand_fc_min
    }
    delta_pass <- pmax(ext$ligand_delta, ext$receptor_delta) >= axis_expand_deltaE_min
    ext <- ext[ext$contains_target | effect_pass | delta_pass, , drop = FALSE]
    ext$perturb_strength <- if ("axis_max_abs_log_fc" %in% colnames(ext)) {
      ext$axis_max_abs_log_fc
    } else {
      pmax(ext$ligand_fc, ext$receptor_fc)
    }

    if (isTRUE(axis_require_family_match) && length(target_families) > 0) {
      ext <- ext %>%
        dplyr::filter(contains_target | family_match)
    }

    if (nrow(ext) > 0) {
      ext <- ext %>%
        dplyr::arrange(
          dplyr::desc(contains_target),
          dplyr::desc(perturb_strength),
          dplyr::desc(family_match),
          dplyr::desc(weight)
        )
      expand_cap <- sanitize_top_k_v3(axis_expand_max_per_target, default_value = nrow(ext))
      propagated_n <- sum(!ext$contains_target)
      if (!is.infinite(expand_cap) && propagated_n >= as.integer(expand_cap)) {
        stop("propagated_axis_safety_cap_reached")
      }
      ext$axis_source <- ifelse(ext$contains_target, "target_and_propagated", "propagated")
    }
  } else if (nrow(ext) > 0) {
    ext$ligand_delta <- axis_side_named_stat_v3(ext$ligand_subunits, delta_max, stat = "max")
    ext$receptor_delta <- axis_side_named_stat_v3(ext$receptor_subunits, delta_max, stat = "max")
    ext$ligand_fc <- axis_side_named_stat_v3(ext$ligand_subunits, fc_log_max, stat = "max")
    ext$receptor_fc <- axis_side_named_stat_v3(ext$receptor_subunits, fc_log_max, stat = "max")
    if (!is.null(E_pert_mat)) {
      ext <- cbind(ext, calc_axis_effect_metrics_v3(ext, E_base_mat[, colnames(E_pert_mat), drop = FALSE], E_pert_mat))
    }
    effect_pass <- if ("axis_max_abs_log_fc" %in% colnames(ext)) {
      ext$axis_max_abs_log_fc >= axis_expand_fc_min
    } else {
      pmax(ext$ligand_fc, ext$receptor_fc) >= axis_expand_fc_min
    }
    delta_pass <- pmax(ext$ligand_delta, ext$receptor_delta) >= axis_expand_deltaE_min
    ext <- ext[effect_pass | delta_pass, , drop = FALSE]
    ext$perturb_strength <- if ("axis_max_abs_log_fc" %in% colnames(ext)) {
      ext$axis_max_abs_log_fc
    } else {
      pmax(ext$ligand_fc, ext$receptor_fc)
    }
    ext <- ext %>%
      dplyr::arrange(dplyr::desc(perturb_strength), dplyr::desc(weight))
    expand_cap <- sanitize_top_k_v3(axis_expand_max_per_target, default_value = nrow(ext))
    if (!is.infinite(expand_cap) && nrow(ext) >= as.integer(expand_cap)) {
      stop("propagated_axis_safety_cap_reached")
    }
  }

  axes <- dplyr::bind_rows(core, ext)
  if (nrow(axes) == 0) {
    fallback <- lr_db[
      axis_side_has_gene_v3(lr_db$ligand_subunits, drug_target) |
        axis_side_has_gene_v3(lr_db$receptor_subunits, drug_target),
      ,
      drop = FALSE
    ]
    if (nrow(fallback) > 0) {
      fallback$axis_source <- "target_direct"
      axes <- fallback
    }
  }
  if (nrow(axes) == 0) {
    if (isTRUE(allow_fallback_head)) {
      axes <- lr_db %>%
        dplyr::slice_head(n = min(max_axes, nrow(lr_db)))
      axes$axis_source <- "fallback_head"
    } else {
      stop(sprintf(
        "No target-related LR axes found for target '%s' (%s). Check target class, LR union coverage, and expression overlap.",
        drug_target,
        target_class
      ))
    }
  }

  axis_key <- paste(axes$ligand, axes$receptor, sep = "\r")
  direct_keys <- unique(axis_key[axes$axis_source %in% c("target_direct")])
  propagated_keys <- unique(axis_key[axes$axis_source %in% c("propagated", "target_and_propagated")])
  axes$axis_source[axis_key %in% intersect(direct_keys, propagated_keys)] <- "target_and_propagated"

  if (!"ligand_delta" %in% colnames(axes)) axes$ligand_delta <- NA_real_
  if (!"receptor_delta" %in% colnames(axes)) axes$receptor_delta <- NA_real_
  if (!"ligand_fc" %in% colnames(axes)) axes$ligand_fc <- NA_real_
  if (!"receptor_fc" %in% colnames(axes)) axes$receptor_fc <- NA_real_
  fill <- is.na(axes$ligand_delta)
  axes$ligand_delta[fill] <- axis_side_named_stat_v3(axes$ligand_subunits[fill], delta_max, stat = "max")
  fill <- is.na(axes$receptor_delta)
  axes$receptor_delta[fill] <- axis_side_named_stat_v3(axes$receptor_subunits[fill], delta_max, stat = "max")
  fill <- is.na(axes$ligand_fc)
  axes$ligand_fc[fill] <- axis_side_named_stat_v3(axes$ligand_subunits[fill], fc_log_max, stat = "max")
  fill <- is.na(axes$receptor_fc)
  axes$receptor_fc[fill] <- axis_side_named_stat_v3(axes$receptor_subunits[fill], fc_log_max, stat = "max")
  if (!is.null(E_pert_mat)) {
    effect_metrics <- calc_axis_effect_metrics_v3(
      axes, E_base_mat[, colnames(E_pert_mat), drop = FALSE], E_pert_mat
    )
    for (column in colnames(effect_metrics)) axes[[column]] <- effect_metrics[[column]]
  }
  axes$axis_effect_score <- if ("axis_max_abs_log_fc" %in% colnames(axes)) {
    axes$axis_max_abs_log_fc
  } else {
    pmax(axes$ligand_fc, axes$receptor_fc, na.rm = TRUE)
  }
  axes$axis_effect_score[!is.finite(axes$axis_effect_score)] <- 0

  axes <- axes %>%
    dplyr::arrange(
      dplyr::desc(axis_source %in% c("target_direct", "target_and_propagated")),
      dplyr::desc(axis_effect_score),
      dplyr::desc(weight)
    )

  max_axes_n <- sanitize_top_k_v3(max_axes, default_value = nrow(axes))
  if (is.infinite(max_axes_n)) max_axes_n <- nrow(axes)
  axes <- axes %>%
    dplyr::distinct(ligand, receptor, ligand_subunits, receptor_subunits, .keep_all = TRUE)
  if (nrow(axes) > max_axes_n) {
    axes <- dplyr::slice_head(axes, n = max_axes_n)
  }

  axes$axis_id <- sprintf("axis_%03d", seq_len(nrow(axes)))
  axes$target <- drug_target
  axes$target_class <- target_class

  attr(axes, "affected_signal_genes") <- affected
  attr(axes, "target_families") <- target_families
  attr(axes, "axis_expand_params") <- list(
    axis_expand_fc_min = axis_expand_fc_min,
    axis_expand_deltaE_min = axis_expand_deltaE_min,
    axis_expand_max_per_target = axis_expand_max_per_target,
    axis_require_family_match = isTRUE(axis_require_family_match),
    allow_fallback_head = isTRUE(allow_fallback_head)
  )
  axes
}


# ------------------------------------------------------------------------------
# Module 6/7/8/9: cell-type-pair communication score + aggregation
# ------------------------------------------------------------------------------

build_spatial_knn_graph_v3 <- function(coords,
                                       k = 6,
                                       distance_weight = c("binary", "gaussian"),
                                       distance_sigma = NULL) {
  distance_weight <- match.arg(distance_weight)

  if (!is.matrix(coords)) {
    coords <- as.matrix(coords)
  }
  n_spots <- nrow(coords)
  if (n_spots < 2) stop("Need at least 2 spots.")
  if (k >= n_spots) k <- n_spots - 1

  nn <- RANN::nn2(
    data = coords,
    query = coords,
    k = k + 1,
    searchtype = "standard"
  )

  nn_idx <- nn$nn.idx[, -1, drop = FALSE]
  nn_dist <- nn$nn.dists[, -1, drop = FALSE]

  edge_i <- rep(seq_len(n_spots), each = k)
  edge_j <- as.vector(t(nn_idx))
  edge_d <- as.vector(t(nn_dist))

  if (distance_weight == "binary") {
    w_ij <- rep(1, length(edge_i))
  } else {
    sigma <- distance_sigma
    if (is.null(sigma) || !is.finite(sigma) || sigma <= 0) {
      sigma <- stats::median(edge_d[is.finite(edge_d)], na.rm = TRUE)
      if (!is.finite(sigma) || sigma <= 0) sigma <- 1
    }
    w_ij <- exp(-(edge_d^2) / (2 * sigma^2))
  }

  list(
    edge_i = edge_i,
    edge_j = edge_j,
    edge_distance = edge_d,
    w_ij = w_ij,
    k = k
  )
}


compute_fc_ratio_mat_v3 <- function(E_base_mat, E_pert_mat) {
  fc_mat <- matrix(1, nrow = nrow(E_base_mat), ncol = ncol(E_base_mat))
  rownames(fc_mat) <- rownames(E_base_mat)
  colnames(fc_mat) <- colnames(E_base_mat)
  base_nz <- E_base_mat > 0
  fc_mat[base_nz] <- E_pert_mat[base_nz] / E_base_mat[base_nz]
  fc_mat[!is.finite(fc_mat)] <- 1
  fc_mat[fc_mat <= 0] <- 1e-8
  fc_mat
}

add_axis_budget_weights_v3 <- function(axes_set, computable = NULL) {
  if (nrow(axes_set) == 0L) {
    axes_set$axis_budget_group <- character(0)
    axes_set$axis_budget_weight <- numeric(0)
    return(axes_set)
  }
  if (is.null(computable)) computable <- rep(TRUE, nrow(axes_set))
  computable <- as.logical(computable)
  if (length(computable) != nrow(axes_set) || anyNA(computable)) {
    stop("computable must contain one non-missing logical value per axis")
  }
  axis_source <- if ("axis_source" %in% colnames(axes_set)) {
    as.character(axes_set$axis_source)
  } else {
    rep("unknown", nrow(axes_set))
  }
  ligand_effect <- if ("ligand_fc" %in% colnames(axes_set)) {
    abs(suppressWarnings(as.numeric(axes_set$ligand_fc)))
  } else {
    rep(0, nrow(axes_set))
  }
  receptor_effect <- if ("receptor_fc" %in% colnames(axes_set)) {
    abs(suppressWarnings(as.numeric(axes_set$receptor_fc)))
  } else {
    rep(0, nrow(axes_set))
  }
  ligand_effect[!is.finite(ligand_effect)] <- 0
  receptor_effect[!is.finite(receptor_effect)] <- 0
  ligand_endpoint <- if ("ligand_subunits" %in% colnames(axes_set)) {
    as.character(axes_set$ligand_subunits)
  } else {
    as.character(axes_set$ligand)
  }
  receptor_endpoint <- if ("receptor_subunits" %in% colnames(axes_set)) {
    as.character(axes_set$receptor_subunits)
  } else {
    as.character(axes_set$receptor)
  }
  ligand_driven <- ligand_effect >= receptor_effect
  propagated_group <- ifelse(
    ligand_driven,
    paste("propagated_ligand", ligand_endpoint, sep = ":"),
    paste("propagated_receptor", receptor_endpoint, sep = ":")
  )
  axis_id <- if ("axis_id" %in% colnames(axes_set)) {
    as.character(axes_set$axis_id)
  } else {
    sprintf("axis_%03d", seq_len(nrow(axes_set)))
  }
  budget_group <- ifelse(
    axis_source == "propagated",
    propagated_group,
    paste("unpooled", axis_id, sep = ":")
  )
  group_size <- table(budget_group[computable])
  axes_set$axis_budget_group <- budget_group
  axes_set$axis_budget_weight <- 0
  axes_set$axis_budget_weight[computable] <-
    1 / as.numeric(group_size[budget_group[computable]])
  axes_set
}

build_observed_anchor_gene_v3 <- function(gene,
                                          st_expression,
                                          prop_matrix,
                                          E_base_mat,
                                          fc_mat,
                                          cell_types,
                                          epsilon = 1e-12) {
  if (!gene %in% colnames(st_expression) ||
      !gene %in% rownames(E_base_mat) ||
      !gene %in% rownames(fc_mat)) {
    return(NULL)
  }

  observed <- as.numeric(st_expression[, gene])
  reference <- as.numeric(E_base_mat[gene, cell_types])
  weights <- sweep(as.matrix(prop_matrix[, cell_types, drop = FALSE]), 2, reference, "*")
  denominator <- rowSums(weights)
  allocable <- is.finite(denominator) & denominator > epsilon
  base <- matrix(0, nrow = nrow(prop_matrix), ncol = length(cell_types),
                 dimnames = list(rownames(prop_matrix), cell_types))
  if (any(allocable)) {
    base[allocable, ] <- weights[allocable, , drop = FALSE] /
      denominator[allocable] * observed[allocable]
  }
  pert <- sweep(base, 2, as.numeric(fc_mat[gene, cell_types]), "*")
  allocated <- rowSums(base)
  mass_error <- allocated[allocable] - observed[allocable]

  list(
    base = base,
    pert = pert,
    audit = data.frame(
      gene = gene,
      observed_total = sum(observed),
      allocated_total = sum(allocated),
      allocable_observed_total = sum(observed[allocable]),
      unallocated_total = sum(observed[!allocable]),
      max_abs_mass_error = if (length(mass_error)) max(abs(mass_error)) else 0,
      observed_spot_n = sum(observed > 0),
      allocable_spot_n = sum(allocable & observed > 0),
      unallocable_spot_n = sum(!allocable & observed > 0),
      stringsAsFactors = FALSE
    )
  )
}

calc_complex_side_spot_ct_v3 <- function(subunits,
                                         baseline_mode,
                                         prop_matrix,
                                         E_base_mat,
                                         fc_mat,
                                         cell_types,
                                         anchor_gene_getter = NULL) {
  subunits <- normalize_gene_symbol_v3(subunits)
  subunits <- subunits[nzchar(subunits)]
  if (!length(subunits)) return(NULL)

  if (identical(baseline_mode, "reference_only")) {
    side <- calc_complex_side_ct_v3(
      subunits = subunits,
      E_base_mat = E_base_mat,
      fc_mat = fc_mat,
      cell_types = cell_types
    )
    if (is.null(side)) return(NULL)
    base <- sweep(as.matrix(prop_matrix[, cell_types, drop = FALSE]), 2, side$base, "*")
    pert <- sweep(base, 2, side$fc, "*")
    return(list(base = base, pert = pert))
  }

  if (is.null(anchor_gene_getter)) stop("observed_anchor requires anchor_gene_getter")
  genes <- lapply(subunits, anchor_gene_getter)
  if (any(vapply(genes, is.null, logical(1)))) return(NULL)
  base <- genes[[1]]$base
  pert <- genes[[1]]$pert
  if (length(genes) > 1L) {
    for (i in 2:length(genes)) {
      base <- pmin(base, genes[[i]]$base)
      pert <- pmin(pert, genes[[i]]$pert)
    }
  }
  list(base = base, pert = pert)
}

build_spatial_score_linear_operator_v3 <- function(coords,
                                                   prop_matrix,
                                                   E_base_mat,
                                                   axes_set,
                                                   st_expression = NULL,
                                                   baseline_mode = c("reference_only", "observed_anchor"),
                                                   k = 6,
                                                   distance_weight = c("binary", "gaussian"),
                                                   distance_sigma = NULL,
                                                   anchor_epsilon = 1e-12) {
  baseline_mode <- match.arg(baseline_mode)
  distance_weight <- match.arg(distance_weight)
  coords <- as.matrix(coords)
  prop_matrix <- as.matrix(prop_matrix)
  E_base_mat <- as.matrix(E_base_mat)
  common_spots <- intersect(rownames(coords), rownames(prop_matrix))
  if (identical(baseline_mode, "observed_anchor")) {
    if (is.null(st_expression)) stop("observed_anchor score operator requires st_expression")
    common_spots <- intersect(common_spots, rownames(st_expression))
  }
  if (!length(common_spots)) stop("score operator has no shared spatial spots")
  coords <- coords[common_spots, , drop = FALSE]
  prop_matrix <- prop_matrix[common_spots, , drop = FALSE]
  if (identical(baseline_mode, "observed_anchor")) {
    st_expression <- st_expression[common_spots, , drop = FALSE]
  }
  cell_types <- intersect(colnames(prop_matrix), colnames(E_base_mat))
  if (!length(cell_types)) stop("score operator has no shared cell types")
  prop_matrix <- prop_matrix[, cell_types, drop = FALSE]
  E_base_mat <- E_base_mat[, cell_types, drop = FALSE]

  axis_genes <- unique(c(
    unlist(lapply(axes_set$ligand_subunits, split_lr_subunits_v3), use.names = FALSE),
    unlist(lapply(axes_set$receptor_subunits, split_lr_subunits_v3), use.names = FALSE)
  ))
  axis_genes <- axis_genes[nzchar(axis_genes)]
  ones_fc <- matrix(1, nrow = nrow(E_base_mat), ncol = length(cell_types),
                    dimnames = list(rownames(E_base_mat), cell_types))
  base_cache <- new.env(parent = emptyenv())
  get_gene_base <- function(gene) {
    if (!exists(gene, envir = base_cache, inherits = FALSE)) {
      value <- if (identical(baseline_mode, "observed_anchor")) {
        anchored <- build_observed_anchor_gene_v3(
          gene = gene,
          st_expression = st_expression,
          prop_matrix = prop_matrix,
          E_base_mat = E_base_mat,
          fc_mat = ones_fc,
          cell_types = cell_types,
          epsilon = anchor_epsilon
        )
        if (is.null(anchored)) NULL else anchored$base
      } else if (gene %in% rownames(E_base_mat)) {
        sweep(prop_matrix, 2, as.numeric(E_base_mat[gene, cell_types]), "*")
      } else {
        NULL
      }
      assign(gene, value, envir = base_cache)
    }
    get(gene, envir = base_cache, inherits = FALSE)
  }
  build_side <- function(subunits) {
    genes <- split_lr_subunits_v3(subunits)
    mats <- lapply(genes, get_gene_base)
    if (!length(genes) || any(vapply(mats, is.null, logical(1)))) return(NULL)
    base <- mats[[1]]
    owner <- matrix(1L, nrow = nrow(base), ncol = ncol(base), dimnames = dimnames(base))
    if (length(mats) > 1L) {
      for (s in 2:length(mats)) {
        replace <- mats[[s]] < base
        base[replace] <- mats[[s]][replace]
        owner[replace] <- s
      }
    }
    list(base = base, owner = owner, genes = genes)
  }

  graph <- build_spatial_knn_graph_v3(
    coords = coords,
    k = k,
    distance_weight = distance_weight,
    distance_sigma = distance_sigma
  )
  edge_i <- graph$edge_i
  edge_j <- graph$edge_j
  edge_w <- graph$w_ij
  spatial_edge_n <- max(1L, length(edge_i))
  column_meta <- expand.grid(
    role = c("ligand", "receptor"),
    gene = axis_genes,
    cell_type = cell_types,
    stringsAsFactors = FALSE
  )
  column_meta$key <- paste(column_meta$role, column_meta$gene, column_meta$cell_type, sep = "::")
  column_index <- stats::setNames(seq_len(nrow(column_meta)), column_meta$key)
  triplet_i <- integer(0)
  triplet_j <- integer(0)
  triplet_x <- numeric(0)
  computable <- logical(nrow(axes_set))

  for (ax in seq_len(nrow(axes_set))) {
    l_side <- build_side(axes_set$ligand_subunits[[ax]])
    r_side <- build_side(axes_set$receptor_subunits[[ax]])
    if (is.null(l_side) || is.null(r_side) || !any(l_side$base != 0) || !any(r_side$base != 0)) next
    computable[[ax]] <- TRUE
    axis_accumulator <- numeric(nrow(column_meta))
    for (a in seq_along(cell_types)) {
      l_base_edge <- l_side$base[edge_i, a]
      l_owner_edge <- l_side$owner[edge_i, a]
      for (b in seq_along(cell_types)) {
        contribution <- edge_w * l_base_edge * r_side$base[edge_j, b] / spatial_edge_n
        if (!any(contribution != 0)) next
        for (owner_id in unique(l_owner_edge)) {
          idx <- column_index[[paste("ligand", l_side$genes[[owner_id]], cell_types[[a]], sep = "::")]]
          axis_accumulator[[idx]] <- axis_accumulator[[idx]] + sum(contribution[l_owner_edge == owner_id])
        }
        r_owner_edge <- r_side$owner[edge_j, b]
        for (owner_id in unique(r_owner_edge)) {
          idx <- column_index[[paste("receptor", r_side$genes[[owner_id]], cell_types[[b]], sep = "::")]]
          axis_accumulator[[idx]] <- axis_accumulator[[idx]] + sum(contribution[r_owner_edge == owner_id])
        }
      }
    }
    nz <- which(axis_accumulator > 0)
    triplet_i <- c(triplet_i, rep.int(ax, length(nz)))
    triplet_j <- c(triplet_j, nz)
    triplet_x <- c(triplet_x, axis_accumulator[nz])
  }
  coefficients <- Matrix::sparseMatrix(
    i = triplet_i,
    j = triplet_j,
    x = triplet_x,
    dims = c(nrow(axes_set), nrow(column_meta)),
    dimnames = list(axes_set$axis_id, column_meta$key)
  )
  list(
    coefficients = as(coefficients, "dgCMatrix"),
    column_meta = column_meta,
    computable = computable,
    spatial_edge_n = as.integer(spatial_edge_n),
    n_spots = as.integer(nrow(coords)),
    k = as.integer(graph$k),
    baseline_mode = baseline_mode,
    linearization = "first_order_absolute_log_fc_at_observed_baseline"
  )
}

score_from_linear_operator_v3 <- function(operator, ligand_fc_mat, receptor_fc_mat) {
  ligand_fc_mat <- as.matrix(ligand_fc_mat)
  receptor_fc_mat <- as.matrix(receptor_fc_mat)
  meta <- operator$column_meta
  delta <- numeric(nrow(meta))
  for (i in seq_len(nrow(meta))) {
    fc_mat <- if (identical(meta$role[[i]], "ligand")) ligand_fc_mat else receptor_fc_mat
    gene <- meta$gene[[i]]
    ct <- meta$cell_type[[i]]
    if (gene %in% rownames(fc_mat) && ct %in% colnames(fc_mat)) {
      value <- suppressWarnings(as.numeric(fc_mat[gene, ct]))
      if (is.finite(value) && value > 0) delta[[i]] <- abs(log(value))
    }
  }
  score <- as.numeric(operator$coefficients %*% delta)
  names(score) <- rownames(operator$coefficients)
  score
}

calc_celltype_pair_communication_v3 <- function(coords,
                                                prop_matrix,
                                                E_base_mat,
                                                E_pert_mat,
                                                axes_set,
                                                st_expression = NULL,
                                                baseline_mode = c("reference_only", "observed_anchor"),
                                                anchor_epsilon = 1e-12,
                                                ligand_fc_mat = NULL,
                                                receptor_fc_mat = NULL,
                                                pair_mode = c("pair", "mixed"),
                                                axis_score_mode = c("unpooled", "budgeted"),
                                                k = 6,
                                                distance_weight = c("binary", "gaussian"),
                                                distance_sigma = NULL,
                                                relative_epsilon = 1e-12) {
  pair_mode <- match.arg(pair_mode)
  axis_score_mode <- match.arg(axis_score_mode)
  distance_weight <- match.arg(distance_weight)
  baseline_mode <- match.arg(baseline_mode)

  if (!is.matrix(coords)) coords <- as.matrix(coords)
  if (!is.matrix(prop_matrix) && !inherits(prop_matrix, "Matrix")) {
    prop_matrix <- as.matrix(prop_matrix)
  }
  if (!is.matrix(E_base_mat) && !inherits(E_base_mat, "Matrix")) {
    E_base_mat <- as.matrix(E_base_mat)
  }
  if (!is.matrix(E_pert_mat) && !inherits(E_pert_mat, "Matrix")) {
    E_pert_mat <- as.matrix(E_pert_mat)
  }

  if (identical(baseline_mode, "observed_anchor")) {
    if (is.null(st_expression)) stop("observed_anchor requires st_expression")
    if (!is.matrix(st_expression) && !inherits(st_expression, "Matrix")) {
      st_expression <- as.matrix(st_expression)
    }
    if (is.null(rownames(st_expression)) || is.null(colnames(st_expression))) {
      stop("st_expression must have spot row names and gene column names")
    }
    observed_values <- if (inherits(st_expression, "Matrix")) st_expression@x else as.numeric(st_expression)
    if (any(!is.finite(observed_values)) || any(observed_values < 0)) {
      stop("st_expression must contain finite non-negative linear values")
    }
  }

  common_spots <- intersect(rownames(coords), rownames(prop_matrix))
  if (identical(baseline_mode, "observed_anchor")) {
    common_spots <- intersect(common_spots, rownames(st_expression))
  }
  if (length(common_spots) == 0) {
    stop("No shared spot names between coords and prop_matrix.")
  }
  coords <- coords[common_spots, , drop = FALSE]
  prop_matrix <- prop_matrix[common_spots, , drop = FALSE]
  if (identical(baseline_mode, "observed_anchor")) {
    st_expression <- st_expression[common_spots, , drop = FALSE]
  }

  cell_types <- colnames(prop_matrix)
  if (!all(cell_types %in% colnames(E_base_mat))) {
    miss <- setdiff(cell_types, colnames(E_base_mat))
    stop("E_base_mat missing cell types: ", paste(miss, collapse = ", "))
  }
  if (!all(cell_types %in% colnames(E_pert_mat))) {
    miss <- setdiff(cell_types, colnames(E_pert_mat))
    stop("E_pert_mat missing cell types: ", paste(miss, collapse = ", "))
  }
  E_base_mat <- E_base_mat[, cell_types, drop = FALSE]
  E_pert_mat <- E_pert_mat[, cell_types, drop = FALSE]

  if (is.null(ligand_fc_mat) || is.null(receptor_fc_mat)) {
    fc_mat <- compute_fc_ratio_mat_v3(E_base_mat, E_pert_mat)
    if (is.null(ligand_fc_mat)) ligand_fc_mat <- fc_mat
    if (is.null(receptor_fc_mat)) receptor_fc_mat <- fc_mat
  }
  if (!is.matrix(ligand_fc_mat) && !inherits(ligand_fc_mat, "Matrix")) {
    ligand_fc_mat <- as.matrix(ligand_fc_mat)
  }
  if (!is.matrix(receptor_fc_mat) && !inherits(receptor_fc_mat, "Matrix")) {
    receptor_fc_mat <- as.matrix(receptor_fc_mat)
  }
  if (!all(cell_types %in% colnames(ligand_fc_mat))) {
    miss <- setdiff(cell_types, colnames(ligand_fc_mat))
    stop("ligand_fc_mat missing cell types: ", paste(miss, collapse = ", "))
  }
  if (!all(cell_types %in% colnames(receptor_fc_mat))) {
    miss <- setdiff(cell_types, colnames(receptor_fc_mat))
    stop("receptor_fc_mat missing cell types: ", paste(miss, collapse = ", "))
  }
  ligand_fc_mat <- ligand_fc_mat[, cell_types, drop = FALSE]
  receptor_fc_mat <- receptor_fc_mat[, cell_types, drop = FALSE]

  anchor_cache <- new.env(parent = emptyenv())
  anchor_gene_getter <- if (identical(baseline_mode, "observed_anchor")) {
    function(gene, fc_mat, cache_namespace) {
      cache_key <- paste(gene, cache_namespace, sep = "::")
      if (!exists(cache_key, envir = anchor_cache, inherits = FALSE)) {
        value <- build_observed_anchor_gene_v3(
          gene = gene,
          st_expression = st_expression,
          prop_matrix = prop_matrix,
          E_base_mat = E_base_mat,
          fc_mat = fc_mat,
          cell_types = cell_types,
          epsilon = anchor_epsilon
        )
        assign(cache_key, value, envir = anchor_cache)
      }
      get(cache_key, envir = anchor_cache, inherits = FALSE)
    }
  } else {
    NULL
  }
  get_side <- function(subunits, fc_mat, cache_namespace) {
    getter <- if (identical(baseline_mode, "observed_anchor")) {
      function(gene) anchor_gene_getter(gene, fc_mat = fc_mat, cache_namespace = cache_namespace)
    } else {
      NULL
    }
    calc_complex_side_spot_ct_v3(
      subunits = subunits,
      baseline_mode = baseline_mode,
      prop_matrix = prop_matrix,
      E_base_mat = E_base_mat,
      fc_mat = fc_mat,
      cell_types = cell_types,
      anchor_gene_getter = getter
    )
  }
  axis_computable <- vapply(seq_len(nrow(axes_set)), function(ax) {
    l_side <- get_side(axis_side_subunits_v3(axes_set, ax, side = "ligand"), ligand_fc_mat, "ligand")
    r_side <- get_side(axis_side_subunits_v3(axes_set, ax, side = "receptor"), receptor_fc_mat, "receptor")
    !is.null(l_side) && !is.null(r_side) &&
      any(l_side$base != 0) && any(r_side$base != 0)
  }, logical(1))
  axes_set <- add_axis_budget_weights_v3(axes_set, computable = axis_computable)

  graph <- build_spatial_knn_graph_v3(
    coords = coords,
    k = k,
    distance_weight = distance_weight,
    distance_sigma = distance_sigma
  )
  edge_i <- graph$edge_i
  edge_j <- graph$edge_j
  edge_w <- graph$w_ij
  edge_d <- graph$edge_distance
  k_eff <- graph$k
  n_edges <- length(edge_i)
  n_spots <- nrow(coords)
  spot_names <- rownames(coords)
  spatial_edge_n <- max(1L, n_edges)
  out_degree <- tabulate(edge_i, nbins = n_spots)
  in_degree <- tabulate(edge_j, nbins = n_spots)

  spot_scores_send <- rep(0, n_spots)
  spot_scores_recv <- rep(0, n_spots)
  names(spot_scores_send) <- spot_names
  names(spot_scores_recv) <- spot_names
  edge_base <- rep(0, n_edges)
  edge_pert <- rep(0, n_edges)
  edge_change <- rep(0, n_edges)

  pair_records <- vector("list", 0)
  axis_audit_records <- vector("list", 0)
  rec_i <- 1L
  audit_i <- 1L

  if (nrow(axes_set) == 0) {
    warning("axes_set is empty; returning zero communication scores.")
  }

  for (ax in seq_len(nrow(axes_set))) {
    l <- axes_set$ligand[[ax]]
    r <- axes_set$receptor[[ax]]
    l_subunits <- axis_side_subunits_v3(axes_set, ax, side = "ligand")
    r_subunits <- axis_side_subunits_v3(axes_set, ax, side = "receptor")
    l_missing <- unique(c(
      setdiff(l_subunits, rownames(E_base_mat)),
      setdiff(l_subunits, rownames(ligand_fc_mat)),
      if (identical(baseline_mode, "observed_anchor")) setdiff(l_subunits, colnames(st_expression)) else character(0)
    ))
    r_missing <- unique(c(
      setdiff(r_subunits, rownames(E_base_mat)),
      setdiff(r_subunits, rownames(receptor_fc_mat)),
      if (identical(baseline_mode, "observed_anchor")) setdiff(r_subunits, colnames(st_expression)) else character(0)
    ))
    axis_audit_records[[audit_i]] <- data.frame(
      axis_id = axes_set$axis_id[[ax]],
      ligand = l,
      receptor = r,
      ligand_subunits = paste(l_subunits, collapse = "|"),
      receptor_subunits = paste(r_subunits, collapse = "|"),
      is_complex = length(l_subunits) > 1 || length(r_subunits) > 1,
      axis_budget_group = axes_set$axis_budget_group[[ax]],
      axis_budget_weight = axes_set$axis_budget_weight[[ax]],
      status = if (length(l_missing) > 0 || length(r_missing) > 0) "missing_required_subunit" else "pending",
      ligand_missing_subunits = paste(l_missing, collapse = "|"),
      receptor_missing_subunits = paste(r_missing, collapse = "|"),
      computed = FALSE,
      stringsAsFactors = FALSE
    )
    current_audit_i <- audit_i
    audit_i <- audit_i + 1L
    if (length(l_missing) > 0 || length(r_missing) > 0) next

    l_side <- get_side(l_subunits, ligand_fc_mat, "ligand")
    r_side <- get_side(r_subunits, receptor_fc_mat, "receptor")
    if (is.null(l_side) || is.null(r_side)) {
      axis_audit_records[[current_audit_i]]$status <- "missing_required_subunit"
      next
    }
    axis_source <- if ("axis_source" %in% colnames(axes_set)) axes_set$axis_source[[ax]] else "unknown"
    axis_budget_group <- axes_set$axis_budget_group[[ax]]
    axis_budget_weight <- axes_set$axis_budget_weight[[ax]]
    axis_compute_weight <- if (identical(axis_score_mode, "unpooled")) 1 else axis_budget_weight
    # 2026-10-17 maintenance fix (ported): apply the axis budget to budgeted_* output columns only once
    budgeted_output_weight <- if (identical(axis_score_mode, "unpooled")) axis_budget_weight else 1
    ligand_fc_meta <- if ("ligand_fc" %in% colnames(axes_set)) as.numeric(axes_set$ligand_fc[[ax]]) else NA_real_
    receptor_fc_meta <- if ("receptor_fc" %in% colnames(axes_set)) as.numeric(axes_set$receptor_fc[[ax]]) else NA_real_
    axis_effect_meta <- if ("axis_effect_score" %in% colnames(axes_set)) as.numeric(axes_set$axis_effect_score[[ax]]) else NA_real_
    if (!is.finite(ligand_fc_meta)) ligand_fc_meta <- NA_real_
    if (!is.finite(receptor_fc_meta)) receptor_fc_meta <- NA_real_
    if (!is.finite(axis_effect_meta)) axis_effect_meta <- NA_real_
    l_base_spot_ct <- l_side$base
    r_base_spot_ct <- r_side$base
    l_pert_spot_ct <- l_side$pert
    r_pert_spot_ct <- r_side$pert

    sender_idx <- which(colSums(l_base_spot_ct != 0) > 0)
    recv_idx <- which(colSums(r_base_spot_ct != 0) > 0)
    if (length(sender_idx) == 0 || length(recv_idx) == 0) {
      axis_audit_records[[current_audit_i]]$status <- "zero_expression"
      next
    }
    axis_audit_records[[current_audit_i]]$status <- "computed"
    axis_audit_records[[current_audit_i]]$computed <- TRUE

    if (pair_mode == "mixed") {
      L_base_edge <- rowSums(l_base_spot_ct[edge_i, , drop = FALSE])
      L_pert_edge <- rowSums(l_pert_spot_ct[edge_i, , drop = FALSE])
      R_base_edge <- rowSums(r_base_spot_ct[edge_j, , drop = FALSE])
      R_pert_edge <- rowSums(r_pert_spot_ct[edge_j, , drop = FALSE])

      C_base <- axis_compute_weight * edge_w * L_base_edge * R_base_edge
      C_pert <- axis_compute_weight * edge_w * L_pert_edge * R_pert_edge

      D_change <- abs(C_pert - C_base)
      s_base <- sum(C_base)
      s_pert <- sum(C_pert)
      s_score <- sum(D_change)
      if (!(s_base == 0 && s_pert == 0 && s_score == 0)) {
        edge_base <- edge_base + C_base
        edge_pert <- edge_pert + C_pert
        edge_change <- edge_change + D_change

        send_add <- rowSums(matrix(D_change, nrow = n_spots, ncol = k_eff, byrow = TRUE))
        spot_scores_send <- spot_scores_send + send_add

        recv_add <- numeric(n_spots)
        recv_rs <- rowsum(D_change, group = edge_j, reorder = FALSE)
        recv_add[as.integer(rownames(recv_rs))] <- as.numeric(recv_rs[, 1])
        spot_scores_recv <- spot_scores_recv + recv_add

        pair_records[[rec_i]] <- data.frame(
          axis_id = axes_set$axis_id[[ax]],
          ligand = l,
          receptor = r,
          ligand_subunits = paste(l_subunits, collapse = "|"),
          receptor_subunits = paste(r_subunits, collapse = "|"),
          axis_source = axis_source,
          axis_budget_group = axis_budget_group,
          axis_budget_weight = axis_budget_weight,
          axis_compute_weight = axis_compute_weight,
          axis_score_mode = axis_score_mode,
          ligand_fc_max_abs_log = ligand_fc_meta,
          receptor_fc_max_abs_log = receptor_fc_meta,
          axis_effect_score = axis_effect_meta,
          sender_cell_type = "MIXED",
          receiver_cell_type = "MIXED",
          raw_base_signal = s_base,
          raw_pert_signal = s_pert,
          pert_signal = s_pert / spatial_edge_n,
          base_signal = s_base / spatial_edge_n,
          signed_change = (s_pert - s_base) / spatial_edge_n,
          raw_score = s_score,
          score = s_score / spatial_edge_n,
          budgeted_base_signal = s_base * budgeted_output_weight / spatial_edge_n,
          budgeted_pert_signal = s_pert * budgeted_output_weight / spatial_edge_n,
          budgeted_score = s_score * budgeted_output_weight / spatial_edge_n,
          relative_change = (s_pert - s_base) / (s_base + relative_epsilon),
          relative_score = s_score / (s_base + relative_epsilon),
          spatial_edge_n = spatial_edge_n,
          n_spots = n_spots,
          k = k_eff,
          stringsAsFactors = FALSE
        )
        rec_i <- rec_i + 1L
      }
    } else {
      for (ia in sender_idx) {
        a <- cell_types[[ia]]
        L_base_edge <- l_base_spot_ct[edge_i, ia]
        L_pert_edge <- l_pert_spot_ct[edge_i, ia]

        for (ib in recv_idx) {
          b <- cell_types[[ib]]
          R_base_edge <- r_base_spot_ct[edge_j, ib]
          R_pert_edge <- r_pert_spot_ct[edge_j, ib]

          C_base <- axis_compute_weight * edge_w * L_base_edge * R_base_edge
          C_pert <- axis_compute_weight * edge_w * L_pert_edge * R_pert_edge

          D_change <- abs(C_pert - C_base)
          s_base <- sum(C_base)
          s_pert <- sum(C_pert)
          s_score <- sum(D_change)
          if (s_base == 0 && s_pert == 0 && s_score == 0) next

          edge_base <- edge_base + C_base
          edge_pert <- edge_pert + C_pert
          edge_change <- edge_change + D_change

          # sender-side: sum_j sum_axis sum_ab abs(delta C)(i,j,...)
          send_add <- rowSums(matrix(D_change, nrow = n_spots, ncol = k_eff, byrow = TRUE))
          spot_scores_send <- spot_scores_send + send_add

          # receiver-side: sum_i sum_axis sum_ab abs(delta C)(i,j,...)
          recv_add <- numeric(n_spots)
          recv_rs <- rowsum(D_change, group = edge_j, reorder = FALSE)
          recv_add[as.integer(rownames(recv_rs))] <- as.numeric(recv_rs[, 1])
          spot_scores_recv <- spot_scores_recv + recv_add

          pair_records[[rec_i]] <- data.frame(
            axis_id = axes_set$axis_id[[ax]],
            ligand = l,
            receptor = r,
            ligand_subunits = paste(l_subunits, collapse = "|"),
            receptor_subunits = paste(r_subunits, collapse = "|"),
            axis_source = axis_source,
            axis_budget_group = axis_budget_group,
            axis_budget_weight = axis_budget_weight,
            axis_compute_weight = axis_compute_weight,
            axis_score_mode = axis_score_mode,
            ligand_fc_max_abs_log = ligand_fc_meta,
            receptor_fc_max_abs_log = receptor_fc_meta,
            axis_effect_score = axis_effect_meta,
            sender_cell_type = a,
            receiver_cell_type = b,
            raw_base_signal = s_base,
            raw_pert_signal = s_pert,
            base_signal = s_base / spatial_edge_n,
            pert_signal = s_pert / spatial_edge_n,
            signed_change = (s_pert - s_base) / spatial_edge_n,
            raw_score = s_score,
            score = s_score / spatial_edge_n,
            budgeted_base_signal = s_base * budgeted_output_weight / spatial_edge_n,
            budgeted_pert_signal = s_pert * budgeted_output_weight / spatial_edge_n,
            budgeted_score = s_score * budgeted_output_weight / spatial_edge_n,
            relative_change = (s_pert - s_base) / (s_base + relative_epsilon),
            relative_score = s_score / (s_base + relative_epsilon),
            spatial_edge_n = spatial_edge_n,
            n_spots = n_spots,
            k = k_eff,
            stringsAsFactors = FALSE
          )
          rec_i <- rec_i + 1L
        }
      }
    }
  }

  pair_scores <- if (length(pair_records) > 0) {
    dplyr::bind_rows(pair_records) %>%
      dplyr::group_by(
        axis_id, ligand, receptor, ligand_subunits, receptor_subunits, axis_source,
        axis_budget_group, axis_budget_weight, axis_compute_weight, axis_score_mode,
        ligand_fc_max_abs_log, receptor_fc_max_abs_log, axis_effect_score,
        sender_cell_type, receiver_cell_type
      ) %>%
      dplyr::summarise(
        raw_base_signal = sum(raw_base_signal),
        raw_pert_signal = sum(raw_pert_signal),
        base_signal = sum(base_signal),
        pert_signal = sum(pert_signal),
        raw_score = sum(raw_score),
        score = sum(score),
        budgeted_base_signal = sum(budgeted_base_signal),
        budgeted_pert_signal = sum(budgeted_pert_signal),
        budgeted_score = sum(budgeted_score),
        spatial_edge_n = dplyr::first(spatial_edge_n),
        n_spots = dplyr::first(n_spots),
        k = dplyr::first(k),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        signed_change = pert_signal - base_signal,
        relative_change = (raw_pert_signal - raw_base_signal) / (raw_base_signal + relative_epsilon),
        relative_score = raw_score / (raw_base_signal + relative_epsilon)
      ) %>%
      dplyr::arrange(dplyr::desc(score), dplyr::desc(abs(signed_change)))
	  } else {
	    data.frame(
	      axis_id = character(0),
	      ligand = character(0),
	      receptor = character(0),
	      ligand_subunits = character(0),
	      receptor_subunits = character(0),
	      axis_source = character(0),
	      axis_budget_group = character(0),
	      axis_budget_weight = numeric(0),
	      axis_compute_weight = numeric(0),
	      axis_score_mode = character(0),
	      ligand_fc_max_abs_log = numeric(0),
	      receptor_fc_max_abs_log = numeric(0),
      axis_effect_score = numeric(0),
      sender_cell_type = character(0),
      receiver_cell_type = character(0),
      raw_base_signal = numeric(0),
      raw_pert_signal = numeric(0),
      base_signal = numeric(0),
      pert_signal = numeric(0),
      signed_change = numeric(0),
      raw_score = numeric(0),
      score = numeric(0),
      budgeted_base_signal = numeric(0),
      budgeted_pert_signal = numeric(0),
      budgeted_score = numeric(0),
      relative_change = numeric(0),
      relative_score = numeric(0),
      spatial_edge_n = integer(0),
      n_spots = integer(0),
      k = integer(0),
      stringsAsFactors = FALSE
    )
  }

  axis_scores <- if (nrow(pair_scores) > 0) {
    pair_scores %>%
      dplyr::group_by(
        axis_id, ligand, receptor, ligand_subunits, receptor_subunits, axis_source,
        axis_budget_group, axis_budget_weight, axis_compute_weight, axis_score_mode,
        ligand_fc_max_abs_log, receptor_fc_max_abs_log, axis_effect_score
      ) %>%
      dplyr::summarise(
        raw_base_signal = sum(raw_base_signal),
        raw_pert_signal = sum(raw_pert_signal),
        base_signal = sum(base_signal),
        pert_signal = sum(pert_signal),
        raw_score = sum(raw_score),
        score = sum(score),
        budgeted_base_signal = sum(budgeted_base_signal),
        budgeted_pert_signal = sum(budgeted_pert_signal),
        budgeted_score = sum(budgeted_score),
        spatial_edge_n = dplyr::first(spatial_edge_n),
        n_spots = dplyr::first(n_spots),
        k = dplyr::first(k),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        signed_change = pert_signal - base_signal,
        relative_change = (raw_pert_signal - raw_base_signal) / (raw_base_signal + relative_epsilon),
        relative_score = raw_score / (raw_base_signal + relative_epsilon)
      ) %>%
      dplyr::arrange(dplyr::desc(score), dplyr::desc(abs(signed_change)))
	  } else {
	    data.frame(
	      axis_id = character(0),
	      ligand = character(0),
	      receptor = character(0),
	      ligand_subunits = character(0),
	      receptor_subunits = character(0),
	      axis_source = character(0),
	      axis_budget_group = character(0),
	      axis_budget_weight = numeric(0),
	      axis_compute_weight = numeric(0),
	      axis_score_mode = character(0),
	      ligand_fc_max_abs_log = numeric(0),
	      receptor_fc_max_abs_log = numeric(0),
      axis_effect_score = numeric(0),
      raw_base_signal = numeric(0),
      raw_pert_signal = numeric(0),
      base_signal = numeric(0),
      pert_signal = numeric(0),
      signed_change = numeric(0),
      raw_score = numeric(0),
      score = numeric(0),
      budgeted_base_signal = numeric(0),
      budgeted_pert_signal = numeric(0),
      budgeted_score = numeric(0),
      relative_change = numeric(0),
      relative_score = numeric(0),
      spatial_edge_n = integer(0),
      n_spots = integer(0),
      k = integer(0),
      stringsAsFactors = FALSE
    )
  }

  axis_audit <- if (length(axis_audit_records) > 0) {
    dplyr::bind_rows(axis_audit_records)
  } else {
    data.frame(
      axis_id = character(0),
      ligand = character(0),
      receptor = character(0),
      ligand_subunits = character(0),
      receptor_subunits = character(0),
      is_complex = logical(0),
      axis_budget_group = character(0),
      axis_budget_weight = numeric(0),
      status = character(0),
      ligand_missing_subunits = character(0),
      receptor_missing_subunits = character(0),
      computed = logical(0),
      stringsAsFactors = FALSE
    )
  }

  spot_scores_send_raw <- spot_scores_send
  spot_scores_recv_raw <- spot_scores_recv
  spot_scores_send <- ifelse(out_degree > 0, spot_scores_send_raw / out_degree, 0)
  spot_scores_recv <- ifelse(in_degree > 0, spot_scores_recv_raw / in_degree, 0)
  names(spot_scores_send) <- spot_names
  names(spot_scores_recv) <- spot_names
  names(spot_scores_send_raw) <- spot_names
  names(spot_scores_recv_raw) <- spot_names

  edge_table <- data.frame(
    sender_idx = edge_i,
    receiver_idx = edge_j,
    sender_spot = spot_names[edge_i],
    receiver_spot = spot_names[edge_j],
    distance = edge_d,
	    w_ij = edge_w,
	    C_base = edge_base,
	    C_pert = edge_pert,
	    C_signed_change = edge_pert - edge_base,
	    score = edge_change,
	    raw_score = edge_change,
	    relative_C_change = (edge_pert - edge_base) / (edge_base + relative_epsilon),
	    relative_score = edge_change / (edge_base + relative_epsilon),
	    spatial_edge_n = 1L,
	    stringsAsFactors = FALSE
  )

  anchor_audit <- if (identical(baseline_mode, "observed_anchor")) {
    cache_keys <- ls(anchor_cache, all.names = TRUE)
    if (length(cache_keys)) {
      dplyr::bind_rows(lapply(cache_keys, function(key) get(key, envir = anchor_cache)$audit)) %>%
        dplyr::distinct(gene, .keep_all = TRUE) %>%
        dplyr::arrange(gene)
    } else {
      data.frame()
    }
  } else {
    data.frame()
  }

  list(
    communication_score = edge_table[, c("sender_idx", "receiver_idx", "sender_spot", "receiver_spot", "distance", "w_ij", "C_base", "C_pert", "C_signed_change", "score", "raw_score", "relative_C_change", "relative_score", "spatial_edge_n"), drop = FALSE],
    spot_scores_send_raw = spot_scores_send_raw,
    spot_scores_recv_raw = spot_scores_recv_raw,
    spot_scores_send = spot_scores_send,
    spot_scores_recv = spot_scores_recv,
    spatial_normalization = list(
      score_definition = paste(
        if (identical(axis_score_mode, "unpooled")) {
          "unpooled mean absolute communication change per directed spatial edge;"
        } else {
          "axis-budget-weighted mean absolute communication change per directed spatial edge;"
        },
        "budgeted_score is retained for endpoint-level communication burden summaries"
      ),
      axis_score_mode = axis_score_mode,
      spatial_edge_n = as.integer(n_edges),
      n_spots = as.integer(n_spots),
      k = as.integer(k_eff),
      baseline_mode = baseline_mode,
      celltype_proportion_usage = if (identical(baseline_mode, "observed_anchor")) {
        "embedded_once_in_observed_anchor"
      } else {
        "multiplied_once_in_reference_baseline"
      },
      spot_sender_definition = "mean outgoing-edge score per spot",
      spot_receiver_definition = "mean incoming-edge score per spot"
    ),
    pair_scores = pair_scores,
    axis_scores = axis_scores,
    axis_audit = axis_audit,
    anchor_audit = anchor_audit,
    spatial_graph = list(
      k = k_eff,
      edge_i = edge_i,
      edge_j = edge_j,
      edge_w = edge_w,
      edge_distance = edge_d
    )
  )
}


# ------------------------------------------------------------------------------
# Active v3.3 observed-anchor single-channel wrapper
# ------------------------------------------------------------------------------

# The active v3.3 observed-anchor method keeps the single-channel design, but treats network
# propagated ligand/receptor changes as part of the same dynamic communication
# prediction output rather than a separate receiver-program channel.
run_st_mirank_v3_core <- function(st_spatial,
                                  sc_avg_log,
                                  sc_st_decon,
                                  grn_list_v3,
                                  drug_target,
                                  target_class = c("tf", "receptor", "ligand", "signaling"),
                                  lr_database = NULL,
                                  receptor_to_tf_map = NULL,
                                  bridge_nodes = NULL,
                                  bridge_edges = NULL,
                                  st_expression = NULL,
                                  baseline_mode = c("reference_only", "observed_anchor"),
                                  alpha = 0.3,
                                  beta = 0.6,
                                  tau = 0.3,
                                  k = 6,
                                  axis_delta_quantile = 0.9,
                                  axis_fc_log_threshold = 0.2,
                                  axis_expand_fc_min = 0.0003,
                                  axis_expand_deltaE_min = 0.01,
                                  axis_expand_max_per_target = 600,
                                  axis_require_family_match = FALSE,
                                  distance_weight = c("binary", "gaussian"),
                                  distance_sigma = NULL,
                                  use_network_propagation = TRUE,
                                  direct_inhibition_mode = c("role_specific", "symmetric"),
                                  pair_mode = c("pair", "mixed"),
                                  axis_score_mode = c("unpooled", "budgeted"),
                                  target_direct_inhibition_strength = 0.8,
                                  target_direct_min_fc = 0.01,
                                  bridge_top_k_tfs = 3,
                                  bridge_receptor_tf_conf_min = 0,
                                  bridge_top_k_receptors = 2,
                                  bridge_lr_conf_min = 0.2,
                                  fallback_ligand = NULL,
                                  fallback_receptor = NULL,
                                  allow_fallback_head = FALSE,
                                  formal_axis_selection = FALSE,
                                  propagation_thresholds = NULL,
                                  grn_null_replicates = 2000L,
                                  grn_null_fdr = 0.05,
                                  grn_null_seed = 20260711L,
                                  grn_null_cores = 1L,
                                  grn_null_swap_multiplier = 2L,
                                  keep_expression_matrices = TRUE,
                                  perturbation_mode = "legacy_v3",
                                  affected_cell_types = character(0),
                                  seed_tfs = character(0),
                                  block_efficiency = 0.8,
                                  receptor_block_efficiency = 0,
                                  receptor_expr_min = 0.1,
                                  ligand_shortcut_route = TRUE,
                                  alpha_range = c(0.3, 0.7)) {
  perturbation_mode <- normalize_perturbation_mode_v4(perturbation_mode)
  target_class <- match.arg(tolower(target_class), c("tf", "receptor", "ligand", "signaling"))
  if (!identical(perturbation_mode, "legacy_v3")) {
    target_class <- target_class_for_mode_v4(perturbation_mode, drug_target, target_class, explicit_class = TRUE)
    if (isTRUE(formal_axis_selection)) stop("v4-dev modality seeds do not yet support the topology-null formal axis selection; set formal_axis_selection = FALSE")
    if (!is.null(alpha_range) && (alpha < alpha_range[1] || alpha > alpha_range[2])) {
      warning(sprintf("alpha=%.3f is outside the recommended v4-dev range [%.2f, %.2f]; continuing.", alpha, alpha_range[1], alpha_range[2]))
    }
    for (nm in c("block_efficiency", "receptor_block_efficiency")) {
      v <- get(nm); if (!is.finite(v) || v < 0 || v > 1) stop(nm, " must be within [0, 1]")
    }
    affected_cell_types <- parse_name_list_v4(affected_cell_types)
    seed_tfs <- parse_name_list_v4(seed_tfs)
  }
  distance_weight <- match.arg(distance_weight)
  direct_inhibition_mode <- match.arg(direct_inhibition_mode)
  pair_mode <- match.arg(pair_mode)
  axis_score_mode <- match.arg(axis_score_mode)
  baseline_mode <- match.arg(baseline_mode)

  alpha <- sanitize_positive_v3(alpha, default_value = 0.7)
  if (alpha >= 1) alpha <- 0.7
  beta <- sanitize_positive_v3(beta, default_value = 0.7)
  tau <- sanitize_positive_v3(tau, default_value = 2.0)
  bridge_top_k_tfs <- sanitize_top_k_v3(bridge_top_k_tfs, default_value = 3L)
  bridge_receptor_tf_conf_min <- sanitize_nonnegative_v3(bridge_receptor_tf_conf_min, default_value = 0)
  bridge_top_k_receptors <- sanitize_top_k_v3(bridge_top_k_receptors, default_value = 2L)
  bridge_lr_conf_min <- sanitize_nonnegative_v3(bridge_lr_conf_min, default_value = 0.2)
  axis_expand_fc_min <- sanitize_nonnegative_v3(axis_expand_fc_min, default_value = 0.01)
  axis_expand_deltaE_min <- sanitize_nonnegative_v3(axis_expand_deltaE_min, default_value = 0.01)
  axis_expand_max_per_target <- sanitize_top_k_v3(axis_expand_max_per_target, default_value = 200L)

  if (!is.matrix(st_spatial)) st_spatial <- as.matrix(st_spatial)
  if (!is.matrix(sc_avg_log) && !inherits(sc_avg_log, "Matrix")) sc_avg_log <- as.matrix(sc_avg_log)
  if (!is.matrix(sc_st_decon) && !inherits(sc_st_decon, "Matrix")) sc_st_decon <- as.matrix(sc_st_decon)
  if (identical(baseline_mode, "observed_anchor")) {
    if (is.null(st_expression)) stop("observed_anchor requires st_expression")
    if (!is.matrix(st_expression) && !inherits(st_expression, "Matrix")) st_expression <- as.matrix(st_expression)
  }

  common_spots <- intersect(rownames(st_spatial), rownames(sc_st_decon))
  if (identical(baseline_mode, "observed_anchor")) {
    common_spots <- intersect(common_spots, rownames(st_expression))
  }
  if (length(common_spots) == 0) stop("No shared spots between st_spatial and sc_st_decon.")
  st_spatial <- st_spatial[common_spots, , drop = FALSE]
  sc_st_decon <- sc_st_decon[common_spots, , drop = FALSE]
  if (identical(baseline_mode, "observed_anchor")) {
    st_expression <- st_expression[common_spots, , drop = FALSE]
  }

  cell_types <- colnames(sc_st_decon)
  if (!all(cell_types %in% colnames(sc_avg_log))) {
    stop("sc_avg_log missing cell types: ", paste(setdiff(cell_types, colnames(sc_avg_log)), collapse = ", "))
  }
  if (!all(cell_types %in% names(grn_list_v3))) {
    stop("grn_list_v3 missing cell types: ", paste(setdiff(cell_types, names(grn_list_v3)), collapse = ", "))
  }
  sc_avg_log <- sc_avg_log[, cell_types, drop = FALSE]

  E_base_mat <- as.matrix(safe_expm1_v3(sc_avg_log))
  all_genes <- rownames(E_base_mat)
  lr_db <- load_lr_database_v3(
    lr_database = lr_database,
    fallback_ligand = fallback_ligand,
    fallback_receptor = fallback_receptor
  )

  delta_list <- list()
  seed_list <- list()
  delta_E_list <- list()
  FC_list <- list()
  E_pert_list <- list()
  direct_inhibition_info <- list()
  seed_notes <- list()
  propagation_mode <- list()
  relay_prior_usage <- list()
  seed_strength_v4 <- list()

  ligand_availability <- NULL
  if (identical(perturbation_mode, "ligand_neutralization")) {
    lig_spot <- if (!is.null(st_expression) && drug_target %in% colnames(st_expression)) {
      as.numeric(st_expression[, drug_target])
    } else if (drug_target %in% rownames(E_base_mat)) {
      as.numeric(as.matrix(sc_st_decon) %*% E_base_mat[drug_target, colnames(sc_st_decon)])
    } else rep(0, nrow(st_spatial))
    avail_raw <- compute_neighbor_ligand_availability_v4(st_spatial, sc_st_decon, lig_spot, k = k)
    ligand_availability <- if (max(avail_raw) > 0) avail_raw / max(avail_raw) else avail_raw
    message("    v4 neighbour ligand availability (", drug_target, "): ",
            paste(sprintf("%s=%.2f", names(ligand_availability), ligand_availability), collapse = "; "))
  }

  # Cell types without a GRN (see build_grn_from_importance_v4) are not propagated: delta = 0 and
  # FC = 1, so their expression is unchanged, but they stay in the communication step.
  no_grn_types <- cell_types[vapply(grn_list_v3[cell_types], is_no_grn_v4, logical(1))]
  if (length(no_grn_types) == length(cell_types)) stop("no cell type has a GRN; the perturbation cannot propagate")
  if (length(no_grn_types)) {
    message(sprintf("    v4: %d/%d cell types have no GRN (not propagated, expression unchanged): %s",
                    length(no_grn_types), length(cell_types), paste(no_grn_types, collapse = "; ")))
  }

  for (ct in cell_types) {
    W <- grn_list_v3[[ct]]
    no_grn <- ct %in% no_grn_types
    if (is.null(W) || (nrow(W) == 0 && !no_grn)) stop("Invalid W for cell type: ", ct)
    receptor_expr <- E_base_mat[, ct]
    names(receptor_expr) <- rownames(E_base_mat)

    if (identical(perturbation_mode, "legacy_v3")) {
      seed_info <- construct_target_seed_v3(
        drug_target = drug_target,
        target_class = target_class,
        cell_type = ct,
        gene_list = rownames(W),
        receptor_to_tf_map = receptor_to_tf_map,
        ligand_receptor_db = lr_db,
        receptor_expression = receptor_expr,
        bridge_top_k_tfs = bridge_top_k_tfs,
        bridge_receptor_tf_conf_min = bridge_receptor_tf_conf_min,
        bridge_top_k_receptors = bridge_top_k_receptors,
        bridge_lr_conf_min = bridge_lr_conf_min
      )
    } else {
      seed_info <- construct_modality_seed_v4(
        mode = perturbation_mode,
        drug_target = drug_target,
        cell_type = ct,
        gene_list = rownames(W),
        receptor_to_tf_map = receptor_to_tf_map,
        ligand_receptor_db = lr_db,
        expression = receptor_expr,
        affected_cell_types = affected_cell_types,
        seed_tfs = seed_tfs,
        ligand_availability = ligand_availability,
        receptor_expr_min = receptor_expr_min,
        bridge_top_k_tfs = bridge_top_k_tfs,
        bridge_receptor_tf_conf_min = bridge_receptor_tf_conf_min,
        ligand_shortcut_route = ligand_shortcut_route
      )
      seed_info$bridge_receptors_used <- seed_info$receptors_used
      seed_info$bridge_tfs_used <- seed_info$seed_tfs_used
      seed_info$bridge_seed_nonzero <- length(seed_info$seed_tfs_used)
      seed_info$bridge_tf_n_used <- length(seed_info$seed_tfs_used)
      seed_info$bridge_receptor_n_used <- length(seed_info$receptors_used)
      seed_info$bridge_entry_modes <- perturbation_mode
      seed_strength_v4[[ct]] <- seed_info$seed_strength
    }

    delta_E_ct <- if (no_grn) {
      stats::setNames(numeric(0), character(0))
    } else if (isTRUE(use_network_propagation)) {
      compute_perturbation_v3(w_mat = W, q_seed = seed_info$q_seed, alpha = alpha)
    } else {
      stats::setNames(rep(0, nrow(W)), rownames(W))
    }
    if (!no_grn && !identical(perturbation_mode, "legacy_v3") && length(seed_info$seed_tfs_used)) {
      # Seeds represent loss of TF activity, not of TF mRNA: keep only the part of a seed TF's
      # response inherited from its regulators, (1 - alpha) * (W %*% delta)_i.
      st <- seed_info$seed_tfs_used
      inherited <- (1 - alpha) * as.numeric((W %*% delta_E_ct[rownames(W)])[match(st, rownames(W))])
      delta_E_ct[st] <- pmin(inherited, 0)
    }
    delta_E_full <- stats::setNames(rep(0, length(all_genes)), all_genes)
    ov <- intersect(names(delta_E_ct), all_genes)
    delta_E_full[ov] <- as.numeric(delta_E_ct[ov])

    map_res <- map_deltaE_to_fold_change_v3(
      delta_E = delta_E_full,
      E_base = E_base_mat[, ct],
      beta = beta,
      tau = tau
    )
    direct_res <- apply_direct_target_inhibition_v3(
      E_base = E_base_mat[, ct],
      E_pert = map_res$E_pert,
      FC = map_res$FC,
      drug_target = drug_target,
      target_class = target_class,
      use_direct_inhibition = identical(perturbation_mode, "legacy_v3") && target_class %in% c("receptor", "ligand"),
      direct_inhibition_mode = direct_inhibition_mode,
      target_direct_inhibition_strength = target_direct_inhibition_strength,
      target_direct_min_fc = target_direct_min_fc
    )
    if (!identical(perturbation_mode, "legacy_v3")) direct_res$reason <- paste0("v4_", perturbation_mode, "_no_mRNA_knockdown")

    delta_list[[ct]] <- seed_info$delta
    seed_list[[ct]] <- seed_info$q_seed
    delta_E_list[[ct]] <- delta_E_full
    FC_list[[ct]] <- direct_res$FC
    E_pert_list[[ct]] <- direct_res$E_pert
    seed_notes[[ct]] <- gsub("^bridge_", "relay_", seed_info$notes)
    if (no_grn) seed_notes[[ct]] <- c(seed_notes[[ct]], paste0(attr(W, "grn_status"), "_not_propagated"))
    propagation_mode[[ct]] <- if (no_grn) "none_no_grn" else if (isTRUE(use_network_propagation)) "unsigned_influence_propagation" else "direct_only"
    direct_inhibition_info[[ct]] <- list(
      applied = isTRUE(direct_res$applied),
      reason = direct_res$reason,
      target_fc = direct_res$target_fc,
      ligand_target_fc_override = direct_res$ligand_target_fc_override,
      receptor_target_fc_override = direct_res$receptor_target_fc_override
    )
    relay_prior_usage[[ct]] <- list(
      relay_seed_nonzero = as.integer(seed_info$bridge_seed_nonzero %||% 0L),
      relay_tf_n = as.integer(seed_info$bridge_tf_n %||% 0L),
      relay_receptor_n_used = as.integer(seed_info$bridge_receptor_n_used %||% 0L),
      relay_tf_n_used = as.integer(seed_info$bridge_tf_n_used %||% 0L),
      relay_receptors_used = as.character(seed_info$bridge_receptors_used %||% character(0)),
      relay_tfs_used = as.character(seed_info$bridge_tfs_used %||% character(0)),
      relay_entry_modes = as.character(seed_info$bridge_entry_modes %||% character(0))
    )
  }

  E_pert_mat <- do.call(cbind, E_pert_list)
  FC_mat <- do.call(cbind, FC_list)
  colnames(E_pert_mat) <- cell_types
  colnames(FC_mat) <- cell_types
  rownames(E_pert_mat) <- all_genes
  rownames(FC_mat) <- all_genes

  ligand_fc_mat <- FC_mat
  receptor_fc_mat <- FC_mat
  if (identical(perturbation_mode, "ligand_neutralization") && drug_target %in% rownames(FC_mat)) {
    # Neutralizing antibody: ligand mRNA is unchanged, but the available (bindable) ligand is reduced.
    ligand_fc_mat[drug_target, ] <- ligand_fc_mat[drug_target, ] * (1 - block_efficiency)
  }
  if (identical(perturbation_mode, "receptor_inhibition") && drug_target %in% rownames(FC_mat) && receptor_block_efficiency > 0) {
    # Receptor-blocking antibody: binding is reduced; a kinase inhibitor keeps this at 0.
    receptor_fc_mat[drug_target, ] <- receptor_fc_mat[drug_target, ] * (1 - receptor_block_efficiency)
  }
  if (identical(perturbation_mode, "legacy_v3") && drug_target %in% rownames(FC_mat)) {
    for (ct in cell_types) {
      info <- direct_inhibition_info[[ct]]
      if (isTRUE(info$applied) && target_class == "receptor") ligand_fc_mat[drug_target, ct] <- info$ligand_target_fc_override
      if (isTRUE(info$applied) && target_class == "ligand") receptor_fc_mat[drug_target, ct] <- info$receptor_target_fc_override
    }
  }

  axes_set <- build_target_related_axes_v3(
    drug_target = drug_target,
    target_class = target_class,
    delta_E_list = delta_E_list,
    ligand_receptor_db = lr_db,
    FC_list = FC_list,
    delta_quantile = axis_delta_quantile,
    fc_log_threshold = axis_fc_log_threshold,
    bridge_nodes = bridge_nodes,
    bridge_edges = bridge_edges,
    axis_expand_fc_min = axis_expand_fc_min,
    axis_expand_deltaE_min = axis_expand_deltaE_min,
    axis_expand_max_per_target = axis_expand_max_per_target,
    axis_require_family_match = axis_require_family_match,
    allow_fallback_head = allow_fallback_head,
    E_base_mat = E_base_mat
  )

  grn_null_summary <- NULL
  if (isTRUE(formal_axis_selection)) {
    grn_null_summary <- compute_grn_null_axis_summary_v3(
      axes_set = axes_set,
      grn_list_v3 = grn_list_v3,
      seed_list = seed_list,
      E_base_mat = E_base_mat,
      drug_target = drug_target,
      target_class = target_class,
      alpha = alpha,
      beta = beta,
      tau = tau,
      direct_inhibition_mode = direct_inhibition_mode,
      target_direct_inhibition_strength = target_direct_inhibition_strength,
      target_direct_min_fc = target_direct_min_fc,
      replicates = grn_null_replicates,
      random_seed = grn_null_seed,
      cores = grn_null_cores,
      swap_multiplier = grn_null_swap_multiplier
    )
    axes_set <- qualify_formal_axes_v3(
      axes_set = axes_set,
      target_class = target_class,
      propagation_thresholds = propagation_thresholds,
      grn_null_summary = grn_null_summary,
      grn_null_fdr = grn_null_fdr
    )
  } else {
    axes_set$effect_threshold <- NA_real_
    axes_set$observed_effect <- axes_set$axis_effect_score
    axes_set$effect_qualified <- NA
    axes_set$empirical_p <- NA_real_
    axes_set$grn_null_fdr <- NA_real_
    axes_set$formal_axis <- TRUE
    axes_set$filter_status <- "formal_filter_not_applied"
    axes_set$filter_reason <- "formal_filter_not_applied"
  }
  formal_axes_set <- axes_set[axes_set$formal_axis %in% TRUE, , drop = FALSE]

  comm <- calc_celltype_pair_communication_v3(
    coords = st_spatial,
    prop_matrix = sc_st_decon,
    E_base_mat = E_base_mat,
    E_pert_mat = E_pert_mat,
    axes_set = formal_axes_set,
    st_expression = st_expression,
    baseline_mode = baseline_mode,
    ligand_fc_mat = ligand_fc_mat,
    receptor_fc_mat = receptor_fc_mat,
    pair_mode = pair_mode,
    axis_score_mode = axis_score_mode,
    k = k,
    distance_weight = distance_weight,
    distance_sigma = distance_sigma
  )

  relay_usage_df <- if (length(relay_prior_usage) > 0) {
    dplyr::bind_rows(lapply(names(relay_prior_usage), function(ct) {
      x <- relay_prior_usage[[ct]]
      data.frame(
        cell_type = ct,
        relay_seed_nonzero = as.integer(x$relay_seed_nonzero %||% 0L),
        relay_tf_n = as.integer(x$relay_tf_n %||% 0L),
        relay_receptor_n_used = as.integer(x$relay_receptor_n_used %||% 0L),
        relay_tf_n_used = as.integer(x$relay_tf_n_used %||% 0L),
        relay_receptors_used = paste(as.character(x$relay_receptors_used %||% character(0)), collapse = ";"),
        relay_tfs_used = paste(as.character(x$relay_tfs_used %||% character(0)), collapse = ";"),
        relay_entry_modes = paste(as.character(x$relay_entry_modes %||% character(0)), collapse = ";"),
        stringsAsFactors = FALSE
      )
    }))
  } else {
    data.frame(
      cell_type = character(0),
      relay_seed_nonzero = integer(0),
      relay_tf_n = integer(0),
      relay_receptor_n_used = integer(0),
      relay_tf_n_used = integer(0),
      relay_receptors_used = character(0),
      relay_tfs_used = character(0),
      relay_entry_modes = character(0),
      stringsAsFactors = FALSE
    )
  }

  result <- list(
    target_info = list(
      method_version = if (identical(perturbation_mode, "legacy_v3")) "ST-MIrank v3.3 observed-anchor unsigned two-entry" else "SpaRWalk v4-dev modality-aware seeds, GRNBoost2-pruned row-normalized GRN",
      perturbation_mode = perturbation_mode,
      affected_cell_types = paste(affected_cell_types, collapse = ";"),
      seed_tfs_requested = paste(seed_tfs, collapse = ";"),
      block_efficiency = if (identical(perturbation_mode, "ligand_neutralization")) block_efficiency else NA_real_,
      receptor_block_efficiency = if (identical(perturbation_mode, "receptor_inhibition")) receptor_block_efficiency else NA_real_,
      receptor_expr_min = receptor_expr_min,
      ligand_shortcut_route = if (identical(perturbation_mode, "ligand_neutralization")) isTRUE(ligand_shortcut_route) else NA,
      grn_normalization = paste(unique(vapply(grn_list_v3[setdiff(cell_types, no_grn_types)], function(w) as.character(attr(w, "normalization") %||% "column_out_degree_v3"), character(1))), collapse = ";"),
      grn_edge_weight_source = paste(unique(vapply(grn_list_v3[setdiff(cell_types, no_grn_types)], function(w) as.character(attr(w, "edge_weight_source") %||% "v3_prior_x_abs_correlation"), character(1))), collapse = ";"),
      grn_absent_cell_types = paste(no_grn_types, collapse = ";"),
      propagation_model = "unsigned_influence",
      output_contract = "propagated_dynamic_communication_prediction",
      drug_target = drug_target,
      target_class = target_class,
      alpha = alpha,
      beta = beta,
      tau = tau,
      k = k,
      distance_weight = distance_weight,
      use_network_propagation = use_network_propagation,
      direct_inhibition_mode = direct_inhibition_mode,
      pair_mode = pair_mode,
      axis_score_mode = axis_score_mode,
      baseline_mode = baseline_mode,
      target_direct_inhibition_strength = target_direct_inhibition_strength,
      target_direct_min_fc = target_direct_min_fc,
      relay_top_k_tfs = if (is.infinite(bridge_top_k_tfs)) NA_integer_ else as.integer(bridge_top_k_tfs),
      relay_receptor_tf_conf_min = as.numeric(bridge_receptor_tf_conf_min),
      relay_top_k_receptors = if (is.infinite(bridge_top_k_receptors)) NA_integer_ else as.integer(bridge_top_k_receptors),
      relay_lr_conf_min = as.numeric(bridge_lr_conf_min),
      axis_expand_fc_min = as.numeric(axis_expand_fc_min),
      axis_expand_deltaE_min = as.numeric(axis_expand_deltaE_min),
      axis_expand_max_per_target = if (is.infinite(axis_expand_max_per_target)) NA_integer_ else as.integer(axis_expand_max_per_target),
      axis_require_family_match = isTRUE(axis_require_family_match),
      allow_fallback_head = isTRUE(allow_fallback_head),
      formal_axis_selection = isTRUE(formal_axis_selection),
      grn_null_replicates = if (isTRUE(formal_axis_selection)) as.integer(grn_null_replicates) else 0L,
      grn_null_fdr = as.numeric(grn_null_fdr),
      grn_null_seed = as.integer(grn_null_seed),
      grn_null_cores = if (isTRUE(formal_axis_selection)) as.integer(grn_null_cores) else 0L,
      grn_null_swap_multiplier = if (isTRUE(formal_axis_selection)) as.integer(grn_null_swap_multiplier) else 0L,
      axis_candidate_n = as.integer(nrow(axes_set)),
      axis_formal_n = as.integer(nrow(formal_axes_set)),
      axis_formal_rejected_n = as.integer(nrow(axes_set) - nrow(formal_axes_set)),
      axis_scored_n = as.integer(nrow(comm$axis_scores)),
      axis_computed_n = as.integer(sum(comm$axis_audit$computed %in% TRUE, na.rm = TRUE)),
      axis_skipped_n = as.integer(nrow(axes_set) - nrow(comm$axis_scores)),
      n_spots = as.integer(comm$spatial_normalization$n_spots),
      spatial_edge_n = as.integer(comm$spatial_normalization$spatial_edge_n),
      score_normalization = comm$spatial_normalization$score_definition,
      relay_seed_nonzero = as.integer(sum(relay_usage_df$relay_seed_nonzero, na.rm = TRUE)),
      relay_tf_n_used = as.integer(sum(relay_usage_df$relay_tf_n_used, na.rm = TRUE))
    ),
    grn_list_v3 = grn_list_v3,
    delta_list = delta_list,
    seed_list = seed_list,
    delta_E_list = delta_E_list,
    FC_list = FC_list,
    axes_set = axes_set,
    formal_axes_set = formal_axes_set,
    grn_null_summary = grn_null_summary,
    communication_score = comm$communication_score,
    spot_scores_send = comm$spot_scores_send,
    spot_scores_recv = comm$spot_scores_recv,
    spot_scores_send_raw = comm$spot_scores_send_raw,
    spot_scores_recv_raw = comm$spot_scores_recv_raw,
    spatial_normalization = comm$spatial_normalization,
    pair_scores = comm$pair_scores,
    axis_scores = comm$axis_scores,
    axis_audit = comm$axis_audit,
    anchor_audit = comm$anchor_audit,
    spatial_graph = comm$spatial_graph,
    spot_coords = st_spatial,
    prop_matrix = sc_st_decon,
    lr_database_used = lr_db,
    lr_db_diagnostics = get_lr_db_diagnostics_v3(lr_db),
    relay_prior_by_cell_type = relay_usage_df,
    seed_notes = seed_notes,
    propagation_mode = propagation_mode,
    direct_inhibition_info = direct_inhibition_info,
    seed_strength_v4 = unlist(seed_strength_v4),
    ligand_availability_v4 = ligand_availability
  )

  if (isTRUE(keep_expression_matrices)) {
    result$E_base_mat <- E_base_mat
    result$E_pert_mat <- E_pert_mat
    result$ligand_fc_mat <- ligand_fc_mat
    result$receptor_fc_mat <- receptor_fc_mat
  }

  class(result) <- c("st_mirank_v3_result", "list")
  result
}

robust_sqrt_score_scale_v3 <- function(x, lower_quantile = 0.02, upper_quantile = 0.98) {
  x <- suppressWarnings(as.numeric(x))
  x[!is.finite(x)] <- 0
  transformed <- sqrt(pmax(x, 0))
  limits <- unname(stats::quantile(
    transformed,
    probs = c(lower_quantile, upper_quantile),
    na.rm = TRUE,
    names = FALSE
  ))
  if (!all(is.finite(limits)) || limits[[2]] <= limits[[1]]) {
    return(rep(0.5, length(transformed)))
  }
  pmin(1, pmax(0, (transformed - limits[[1]]) / (limits[[2]] - limits[[1]])))
}

save_spatial_score_maps_v3 <- function(result,
                                       spatial_dir,
                                       out_dir,
                                       sample_id = NULL,
                                       file_prefix = NULL,
                                       lower_quantile = 0.02,
                                       upper_quantile = 0.98,
                                       png_width = 3300,
                                       png_height = 1250,
                                       png_resolution = 300) {
  required_packages <- c("ggplot2", "ggforce", "patchwork", "png", "jsonlite")
  missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_packages) > 0) {
    stop(sprintf(
      "Spatial score plotting requires packages: %s",
      paste(missing_packages, collapse = ", ")
    ))
  }

  spatial_dir <- normalizePath(path.expand(spatial_dir), winslash = "/", mustWork = TRUE)
  image_path <- file.path(spatial_dir, "tissue_hires_image.png")
  scalefactor_path <- file.path(spatial_dir, "scalefactors_json.json")
  if (!file.exists(image_path) || !file.exists(scalefactor_path)) {
    stop("spatial_dir must contain tissue_hires_image.png and scalefactors_json.json")
  }
  if (is.null(result$spot_coords) || ncol(result$spot_coords) < 2) {
    stop("result$spot_coords must contain full-resolution x/y coordinates")
  }
  if (is.null(result$spot_scores_send) || is.null(result$spot_scores_recv)) {
    stop("result must contain spot_scores_send and spot_scores_recv")
  }

  image <- png::readPNG(image_path)
  scalefactors <- jsonlite::fromJSON(scalefactor_path)
  hires_scale <- as.numeric(scalefactors$tissue_hires_scalef)
  spot_diameter_fullres <- as.numeric(scalefactors$spot_diameter_fullres)
  if (!is.finite(hires_scale) || hires_scale <= 0 ||
      !is.finite(spot_diameter_fullres) || spot_diameter_fullres <= 0) {
    stop("Invalid tissue_hires_scalef or spot_diameter_fullres")
  }

  coords <- as.data.frame(result$spot_coords)
  colnames(coords)[1:2] <- c("x_fullres", "y_fullres")
  coords$spot <- rownames(result$spot_coords)
  if (is.null(coords$spot) || any(!nzchar(coords$spot))) {
    stop("result$spot_coords must have spot barcodes as row names")
  }
  if (!all(coords$spot %in% names(result$spot_scores_send)) ||
      !all(coords$spot %in% names(result$spot_scores_recv))) {
    stop("Spot names in coordinates and sender/receiver scores do not match")
  }

  image_height <- dim(image)[1]
  image_width <- dim(image)[2]
  plot_data <- data.frame(
    spot = coords$spot,
    x_fullres = as.numeric(coords$x_fullres),
    y_fullres = as.numeric(coords$y_fullres),
    x_hires = as.numeric(coords$x_fullres) * hires_scale,
    y_hires = image_height - as.numeric(coords$y_fullres) * hires_scale,
    spot_radius_hires = spot_diameter_fullres * hires_scale / 2,
    sender_score = as.numeric(result$spot_scores_send[coords$spot]),
    receiver_score = as.numeric(result$spot_scores_recv[coords$spot]),
    stringsAsFactors = FALSE
  )
  plot_data$sender_display_score <- robust_sqrt_score_scale_v3(
    plot_data$sender_score, lower_quantile, upper_quantile
  )
  plot_data$receiver_display_score <- robust_sqrt_score_scale_v3(
    plot_data$receiver_score, lower_quantile, upper_quantile
  )

  if (is.null(sample_id) || !nzchar(sample_id)) {
    sample_id <- as.character(result$target_info$sample_id %||% "sample")
  }
  if (is.null(file_prefix) || !nzchar(file_prefix)) {
    target <- as.character(result$target_info$drug_target %||% "target")
    file_prefix <- sprintf("%s_v3_%s_spatial_score", sample_id, target)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  image_layer <- function() {
    ggplot2::annotation_raster(
      image,
      xmin = 0,
      xmax = image_width,
      ymin = 0,
      ymax = image_height,
      interpolate = TRUE
    )
  }
  base_theme <- ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 12),
      plot.margin = ggplot2::margin(8, 8, 8, 8)
    )
  he_plot <- ggplot2::ggplot() +
    image_layer() +
    ggplot2::coord_fixed(xlim = c(0, image_width), ylim = c(0, image_height), expand = FALSE) +
    ggplot2::labs(title = sprintf("%s | H&E", sample_id)) +
    base_theme

  make_score_plot <- function(score_column, title) {
    score_data <- plot_data
    score_data$display_score <- score_data[[score_column]]
    ggplot2::ggplot() +
      image_layer() +
      ggforce::geom_circle(
        data = score_data,
        ggplot2::aes(
          x0 = x_hires,
          y0 = y_hires,
          r = spot_radius_hires,
          fill = display_score,
          colour = display_score
        ),
        linewidth = 0.3,
        alpha = 1,
        n = 64
      ) +
      ggplot2::scale_fill_gradientn(
        colours = c("#2166AC", "#67A9CF", "#D1E5F0", "#F2F2EE", "#FDDBC7", "#EF8A62", "#B2182B"),
        values = c(0, 0.18, 0.36, 0.50, 0.64, 0.82, 1),
        limits = c(0, 1),
        breaks = c(0, 0.5, 1),
        labels = c("Low", "Mid", "High"),
        name = "Score\n(sqrt, 2-98%)"
      ) +
      ggplot2::scale_colour_gradientn(
        colours = c("#2166AC", "#67A9CF", "#D1E5F0", "#F2F2EE", "#FDDBC7", "#EF8A62", "#B2182B"),
        values = c(0, 0.18, 0.36, 0.50, 0.64, 0.82, 1),
        limits = c(0, 1),
        guide = "none"
      ) +
      ggplot2::coord_fixed(xlim = c(0, image_width), ylim = c(0, image_height), expand = FALSE) +
      ggplot2::labs(title = sprintf("%s | %s", sample_id, title)) +
      base_theme +
      ggplot2::theme(
        legend.title = ggplot2::element_text(size = 9, face = "bold"),
        legend.text = ggplot2::element_text(size = 8),
        legend.key.height = grid::unit(24, "mm")
      )
  }

  sender_plot <- make_score_plot("sender_display_score", "Sender score")
  receiver_plot <- make_score_plot("receiver_display_score", "Receiver score")
  combined_plot <- patchwork::wrap_plots(
    list(he_plot, sender_plot, receiver_plot),
    nrow = 1,
    guides = "collect"
  ) + patchwork::plot_annotation(
    title = sprintf("%s: H&E-aligned V3 spatial communication score", sample_id),
    subtitle = "Spot diameter and coordinates use the original Cell Ranger spatial metadata"
  ) & ggplot2::theme(legend.position = "right")

  png_path <- file.path(out_dir, paste0(file_prefix, ".png"))
  pdf_path <- file.path(out_dir, paste0(file_prefix, ".pdf"))
  data_path <- file.path(out_dir, paste0(file_prefix, "_display_data.csv"))
  manifest_path <- file.path(out_dir, paste0(file_prefix, "_plot_manifest.csv"))

  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(
      png_path,
      width = png_width,
      height = png_height,
      res = png_resolution,
      background = "white"
    )
    print(combined_plot)
    grDevices::dev.off()
  } else {
    ggplot2::ggsave(
      png_path,
      combined_plot,
      width = png_width / png_resolution,
      height = png_height / png_resolution,
      units = "in",
      dpi = png_resolution,
      bg = "white"
    )
  }
  ggplot2::ggsave(
    pdf_path,
    combined_plot,
    width = png_width / png_resolution,
    height = png_height / png_resolution,
    units = "in",
    device = grDevices::cairo_pdf
  )
  utils::write.csv(plot_data, data_path, row.names = FALSE)
  utils::write.csv(
    data.frame(
      item = c(
        "sample_id", "spatial_dir", "tissue_hires_image", "scalefactors_json",
        "tissue_hires_scalef", "spot_diameter_fullres", "spot_diameter_hires",
        "spot_fill_alpha", "spot_outline", "spot_outline_width_mm", "score_transform", "score_quantiles"
      ),
      value = c(
        sample_id, spatial_dir, image_path, scalefactor_path,
        hires_scale, spot_diameter_fullres, spot_diameter_fullres * hires_scale,
        1, "same_score_colour", 0.3, "sqrt_then_within_section_quantile_rescale",
        sprintf("%.3f,%.3f", lower_quantile, upper_quantile)
      ),
      stringsAsFactors = FALSE
    ),
    manifest_path,
    row.names = FALSE
  )

  list(
    png = png_path,
    pdf = pdf_path,
    display_data = data_path,
    manifest = manifest_path,
    spot_diameter_hires = spot_diameter_fullres * hires_scale
  )
}
