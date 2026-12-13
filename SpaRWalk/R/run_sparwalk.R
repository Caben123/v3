#' Return Locked Default Parameters for SpaRWalk v4-dev
#'
#' Returns the benchmark-locked concise default parameters established on the
#' 5-patient pure-forward biophysical benchmark (Figure 2, commit `764b99f`):
#' `alpha = 0.3`, `beta = 0.6`, `tau = 0.3`, `k = 6`, `bridge_top_k_tfs = 3`,
#' `receptor_expr_min = 0.1`, and `block_efficiency = 0.8`.
#'
#' @return A named list of default SpaRWalk parameters.
#' @export
sparwalk_default_params <- function() {
  list(
    alpha = 0.3,
    beta = 0.6,
    tau = 0.3,
    k = 6L,
    bridge_top_k_tfs = 3L,
    bridge_top_k_receptors = 2L,
    bridge_receptor_tf_conf_min = 0,
    bridge_lr_conf_min = 0.2,
    bridge_max_path_depth = 4L,
    receptor_expr_min = 0.1,
    block_efficiency = 0.8,
    receptor_block_efficiency = 0,
    ligand_shortcut_route = TRUE,
    axis_expand_fc_min = 0.0003,
    axis_expand_deltaE_min = 0.01,
    axis_expand_max_per_target = 5000L,
    relative_min_base_quantile = 0.10,
    distance_weight = "binary",
    pair_mode = "pair",
    axis_score_mode = "unpooled"
  )
}

#' Run SpaRWalk Target-Induced Spatial Communication Prediction
#'
#' Unified package entry point for SpaRWalk v4-dev. Propagates a drug-target
#' perturbation through cell-type-specific GRNs via random walk with restart
#' (RWR), projects predicted expression fold changes onto pre-treatment spatial
#' transcriptomics data, and computes spot-level spatial scores, ligand-receptor
#' (LR) communication axis rankings (both relative and absolute), and directed
#' cell-type-pair communication rankings (`sender -> receiver`).
#'
#' @param st_spatial Numeric matrix (`n_spots x 2`) of spatial spot coordinates
#'   with spot barcodes as row names.
#' @param sc_avg_log Numeric matrix (`n_genes x n_cell_types`) of per-cell-type
#'   mean expression on `log1p` scale.
#' @param sc_st_decon Numeric matrix (`n_spots x n_cell_types`) of cell-type
#'   deconvolution proportions (rows sum to 1).
#' @param grn_list Named list of cell-type-specific sparse GRN matrices
#'   (rows = target genes, cols = TFs), as returned by `build_celltype_grns()`.
#' @param drug_target Character scalar specifying the target gene symbol (e.g.
#'   `"NTN1"`, `"ADORA2A"`, `"EGFR"`, `"KRAS"`).
#' @param perturbation_mode Drug mechanism of action:
#'   `"ligand_neutralization"`, `"receptor_inhibition"`,
#'   `"intracellular_inhibition"`, or `"legacy_v3"`.
#' @param lr_database Standardized LR prior `data.frame` or path to a TSV/CSV
#'   LR database (e.g. `lr_union_v3.tsv`).
#' @param st_expression Optional spot-by-gene expression matrix (`n_spots x n_genes`).
#'   Required when `baseline_mode = "observed_anchor"`.
#' @param st_expression_scale Scale of `st_expression`: `"linear"` or `"log1p"`.
#'   When `"log1p"`, values are converted to linear scale via `expm1()` before
#'   observed-anchor scoring.
#' @param baseline_mode `"observed_anchor"` (default when `st_expression` is
#'   provided) or `"reference_only"`.
#' @param bridge_nodes Optional bridge prior nodes `data.frame` or file path.
#' @param bridge_edges Optional bridge prior edges `data.frame` or file path.
#' @param receptor_to_tf_map Optional precomputed receptor/root-to-TF mapping
#'   `data.frame` with columns `receptor`, `tf`, `weight`.
#' @param target_class Optional target class (`"ligand"`, `"receptor"`, `"tf"`,
#'   `"signaling"`). Automatically inferred from `perturbation_mode` when `NULL`.
#' @param affected_cell_types Character vector of affected cell types (required
#'   for `"intracellular_inhibition"`, optional restriction for
#'   `"receptor_inhibition"`).
#' @param seed_tfs Optional character vector of manually specified seed TFs
#'   (equal weight; overrides bridge-selected TFs when non-empty).
#' @param sample_id Sample identifier recorded in output tables and figures.
#' @param alpha RWR restart probability (locked default `0.3`).
#' @param beta Fold-change scaling factor (locked default `0.6`).
#' @param tau Soft-cap truncation bound on `delta_E` (locked default `0.3`).
#' @param k Number of spatial nearest neighbors per spot (locked default `6L`).
#' @param bridge_top_k_tfs Top-K seed TFs selected per bridge root (locked
#'   default `3L`).
#' @param receptor_expr_min Linear-scale expression floor for cognate receptor
#'   gating (locked default `0.1`).
#' @param block_efficiency Direct ligand neutralization efficiency in `[0, 1]`
#'   (locked default `0.8`).
#' @param receptor_block_efficiency Direct receptor blocking efficiency in
#'   `[0, 1]` (default `0` for small-molecule inhibitors).
#' @param ligand_shortcut_route Logical; include ligand-rooted shortcut paths in
#'   `ligand_neutralization` mode (default `TRUE`).
#' @param bridge_max_path_depth Maximum directed hops in the bridge network
#'   (default `4L`).
#' @param axis_expand_fc_min Minimum `|log FC|` to admit propagated LR axes
#'   (default `0.0003`).
#' @param axis_expand_deltaE_min Minimum `|delta_E|` to admit propagated LR axes
#'   (default `0.01`).
#' @param axis_expand_max_per_target Maximum candidate LR axes per target
#'   (default `5000L`).
#' @param relative_min_base_quantile Baseline signal quantile floor for
#'   propagated axes in relative-change ranking (default `0.10`). Target-direct
#'   axes are always exempt.
#' @param distance_weight Spatial edge weighting: `"binary"` (default) or
#'   `"gaussian"`.
#' @param pair_mode `"pair"` (default, cell-type-pair resolved) or `"mixed"`.
#' @param axis_score_mode `"unpooled"` (default) or `"budgeted"`.
#' @param keep_expression_matrices Logical; retain `E_base_mat`, `E_pert_mat`,
#'   `ligand_fc_mat`, and `receptor_fc_mat` in the returned object (default `TRUE`).
#' @param ... Additional arguments forwarded to `run_st_mirank_v3_core()`.
#'
#' @return An S3 object of class `c("sparwalk_result", "st_mirank_v3_result", "list")`
#'   containing `axis_scores` (with `rank_relative` and `rank_absolute`),
#'   `pair_scores` (directed `sender_cell_type -> receiver_cell_type`),
#'   `spot_scores_send`, `spot_scores_recv`, `spot_coords`, `prop_matrix`,
#'   `grn_status`, `parameters`, and full intermediate perturbation outputs.
#' @export
run_sparwalk <- function(st_spatial,
                         sc_avg_log,
                         sc_st_decon,
                         grn_list,
                         drug_target,
                         perturbation_mode = c(
                           "ligand_neutralization",
                           "receptor_inhibition",
                           "intracellular_inhibition",
                           "legacy_v3"
                         ),
                         lr_database,
                         st_expression = NULL,
                         st_expression_scale = c("linear", "log1p"),
                         baseline_mode = NULL,
                         bridge_nodes = NULL,
                         bridge_edges = NULL,
                         receptor_to_tf_map = NULL,
                         target_class = NULL,
                         affected_cell_types = character(0),
                         seed_tfs = character(0),
                         sample_id = "sample",
                         alpha = 0.3,
                         beta = 0.6,
                         tau = 0.3,
                         k = 6L,
                         bridge_top_k_tfs = 3L,
                         receptor_expr_min = 0.1,
                         block_efficiency = 0.8,
                         receptor_block_efficiency = 0,
                         ligand_shortcut_route = TRUE,
                         bridge_max_path_depth = 4L,
                         axis_expand_fc_min = 0.0003,
                         axis_expand_deltaE_min = 0.01,
                         axis_expand_max_per_target = 5000L,
                         relative_min_base_quantile = 0.10,
                         distance_weight = c("binary", "gaussian"),
                         pair_mode = c("pair", "mixed"),
                         axis_score_mode = c("unpooled", "budgeted"),
                         keep_expression_matrices = TRUE,
                         ...) {
  perturbation_mode <- match.arg(perturbation_mode)
  st_expression_scale <- match.arg(st_expression_scale)
  distance_weight <- match.arg(distance_weight)
  pair_mode <- match.arg(pair_mode)
  axis_score_mode <- match.arg(axis_score_mode)

  if (is.null(baseline_mode)) {
    baseline_mode <- if (is.null(st_expression)) "reference_only" else "observed_anchor"
  }
  baseline_mode <- match.arg(baseline_mode, c("observed_anchor", "reference_only"))

  if (!is.null(st_expression) && identical(st_expression_scale, "log1p")) {
    st_expression <- safe_expm1_v3(st_expression)
  }

  # Standardize LR database
  lr_db <- if (is.character(lr_database) && length(lr_database) == 1L) {
    load_lr_database_v3(lr_database = lr_database)
  } else {
    standardize_lr_database_v3(lr_database)
  }

  # Resolve target_class from perturbation_mode when not explicitly supplied
  if (is.null(target_class) || !nzchar(as.character(target_class))) {
    target_class <- switch(
      perturbation_mode,
      ligand_neutralization = "ligand",
      receptor_inhibition = "receptor",
      intracellular_inhibition = "signaling",
      legacy_v3 = "tf"
    )
  }

  # Build bridge prior & receptor-to-TF map (including v4 receptor-rooted route
  # for ligand neutralization, matching R/run_st_mirank_real_data_v4_dev.R)
  bridge_nodes_df <- bridge_nodes
  bridge_edges_df <- bridge_edges
  rt_map <- receptor_to_tf_map

  if (!is.null(bridge_edges) || !is.null(bridge_nodes)) {
    focus_rec <- infer_bridge_focus_receptors_v3(
      drug_target = drug_target,
      target_class = target_class,
      lr_db = lr_db
    )
    focus_roots <- if (target_class %in% c("ligand", "signaling")) {
      normalize_gene_symbol_v3(drug_target)
    } else {
      NULL
    }
    bp <- load_bridge_prior_v3(
      bridge_nodes = bridge_nodes,
      bridge_edges = bridge_edges,
      receptor_to_tf_map = rt_map,
      focus_receptors = focus_rec,
      focus_signaling_roots = focus_roots,
      bridge_max_path_depth = as.integer(bridge_max_path_depth)
    )
    bridge_nodes_df <- bp$bridge_nodes
    bridge_edges_df <- bp$bridge_edges
    rt_map <- bp$receptor_to_tf_map

    if (identical(perturbation_mode, "ligand_neutralization") && length(focus_rec) > 0L) {
      rec_map_v4 <- build_receptor_tf_map_from_bridge_v3(
        bridge_edges = bridge_edges_df,
        focus_receptors = focus_rec,
        focus_signaling_roots = NULL,
        max_path_depth = as.integer(bridge_max_path_depth)
      )
      if (!is.null(rec_map_v4) && nrow(rec_map_v4) > 0L) {
        rt_map <- dplyr::bind_rows(rt_map, rec_map_v4) %>%
          dplyr::distinct(receptor, tf, .keep_all = TRUE)
      }
    }
  }

  res <- run_st_mirank_v3_core(
    st_spatial = st_spatial,
    sc_avg_log = sc_avg_log,
    sc_st_decon = sc_st_decon,
    grn_list_v3 = grn_list,
    drug_target = drug_target,
    target_class = target_class,
    lr_database = lr_db,
    receptor_to_tf_map = rt_map,
    bridge_nodes = bridge_nodes_df,
    bridge_edges = bridge_edges_df,
    st_expression = st_expression,
    baseline_mode = baseline_mode,
    alpha = alpha,
    beta = beta,
    tau = tau,
    k = as.integer(k),
    axis_expand_fc_min = axis_expand_fc_min,
    axis_expand_deltaE_min = axis_expand_deltaE_min,
    axis_expand_max_per_target = axis_expand_max_per_target,
    distance_weight = distance_weight,
    pair_mode = pair_mode,
    axis_score_mode = axis_score_mode,
    bridge_top_k_tfs = bridge_top_k_tfs,
    formal_axis_selection = FALSE,
    keep_expression_matrices = keep_expression_matrices,
    perturbation_mode = perturbation_mode,
    affected_cell_types = affected_cell_types,
    seed_tfs = seed_tfs,
    block_efficiency = block_efficiency,
    receptor_block_efficiency = receptor_block_efficiency,
    receptor_expr_min = receptor_expr_min,
    ligand_shortcut_route = ligand_shortcut_route,
    ...
  )

  # Apply v4-dev relative & absolute ranking columns to axis_scores
  if (nrow(res$axis_scores) > 0L) {
    a <- res$axis_scores
    pos_base <- a$base_signal[is.finite(a$base_signal) & a$base_signal > 0]
    base_thr <- if (length(pos_base) > 0L) {
      stats::quantile(
        pos_base,
        probs = relative_min_base_quantile,
        na.rm = TRUE,
        names = FALSE
      )
    } else {
      0
    }
    is_target_axis <- grepl("target", as.character(a$axis_source))
    a$relative_eligible <- is.finite(a$base_signal) &
      a$base_signal > 0 &
      (a$base_signal >= base_thr | is_target_axis)
    a$relative_eligible_reason <- ifelse(
      !a$relative_eligible,
      "below_baseline_threshold",
      ifelse(is_target_axis & a$base_signal < base_thr, "target_axis_exempt", "baseline_ok")
    )
    a$relative_min_base_threshold <- as.numeric(base_thr)
    a$rank_relative <- NA_integer_
    if (any(a$relative_eligible)) {
      a$rank_relative[a$relative_eligible] <- rank(
        -a$relative_score[a$relative_eligible],
        ties.method = "min"
      )
    }
    a$rank_absolute <- rank(-a$score, ties.method = "min")
    a <- a[order(is.na(a$rank_relative), a$rank_relative, a$rank_absolute), , drop = FALSE]
    rownames(a) <- NULL
    res$axis_scores <- a
  }

  # Per-cell-type GRN & seed status summary
  grn_status_df <- do.call(rbind, lapply(names(res$FC_list), function(ct) {
    W <- res$grn_list_v3[[ct]]
    q <- res$seed_list[[ct]]
    ss <- res$seed_strength_v4
    data.frame(
      cell_type = ct,
      grn_status = as.character(attr(W, "grn_status") %||% "grn_built"),
      grn_genes = nrow(W),
      grn_edges = as.integer(Matrix::nnzero(W)),
      row_lambda = as.numeric(attr(W, "row_lambda") %||% NA_real_),
      propagation = as.character(res$propagation_mode[[ct]]),
      seed_strength = if (ct %in% names(ss)) as.numeric(ss[[ct]]) else NA_real_,
      seed_tfs_used = paste(names(q)[abs(q) > 1e-12], collapse = ";"),
      genes_with_fc_change = as.integer(sum(abs(res$FC_list[[ct]] - 1) > 1e-12)),
      seed_notes = paste(res$seed_notes[[ct]], collapse = ";"),
      stringsAsFactors = FALSE
    )
  }))
  rownames(grn_status_df) <- NULL

  res$target_info$sample_id <- as.character(sample_id)
  res$grn_status <- grn_status_df
  res$parameters <- list(
    sample_id = as.character(sample_id),
    drug_target = as.character(drug_target),
    perturbation_mode = perturbation_mode,
    target_class = target_class,
    baseline_mode = baseline_mode,
    alpha = alpha,
    beta = beta,
    tau = tau,
    k = as.integer(k),
    bridge_top_k_tfs = as.integer(bridge_top_k_tfs),
    receptor_expr_min = receptor_expr_min,
    block_efficiency = block_efficiency,
    receptor_block_efficiency = receptor_block_efficiency,
    ligand_shortcut_route = ligand_shortcut_route,
    relative_min_base_quantile = relative_min_base_quantile
  )

  class(res) <- c("sparwalk_result", "st_mirank_v3_result", "list")
  res
}

#' @export
print.sparwalk_result <- function(x, ...) {
  ti <- x$target_info
  cat("SpaRWalk Result (v4-dev)\n")
  cat(sprintf(
    "  Sample: %s | Target: %s | Mode: %s\n",
    as.character(ti$sample_id %||% "sample"),
    as.character(ti$drug_target %||% ""),
    as.character(x$parameters$perturbation_mode %||% ti$perturbation_mode %||% "")
  ))
  cat(sprintf(
    "  Params: alpha=%.3g, beta=%.3g, tau=%.3g, k=%d, bridge_top_k_tfs=%d\n",
    as.numeric(ti$alpha %||% NA),
    as.numeric(ti$beta %||% NA),
    as.numeric(ti$tau %||% NA),
    as.integer(ti$k %||% NA),
    as.integer(ti$relay_top_k_tfs %||% NA)
  ))
  cat(sprintf(
    "  Spatial: %d spots, %d directed edges | Cell types: %d\n",
    as.integer(ti$n_spots %||% nrow(x$spot_coords)),
    as.integer(ti$spatial_edge_n %||% NA),
    ncol(x$prop_matrix)
  ))
  cat(sprintf(
    "  LR Axes: %d candidate -> %d scored (%d relative-eligible)\n",
    as.integer(ti$axis_candidate_n %||% nrow(x$axes_set)),
    as.integer(nrow(x$axis_scores)),
    as.integer(sum(x$axis_scores$relative_eligible %in% TRUE, na.rm = TRUE))
  ))
  invisible(x)
}

#' @export
summary.sparwalk_result <- function(object, top_n = 5L, ...) {
  print(object)
  cat("\nTop LR Communication Axes (relative_score):\n")
  top_lr <- rank_lr_axes(object, by = "relative", top_n = top_n)
  if (nrow(top_lr) > 0L) {
    print(top_lr[, c("rank", "axis_label", "score", "relative_score", "base_signal", "is_target_direct"), drop = FALSE], row.names = FALSE)
  } else {
    cat("  (none)\n")
  }
  cat("\nTop Directed Cell-Type Pairs (sender -> receiver):\n")
  top_ct <- rank_celltype_pairs(object, by = "score", top_n = top_n)
  if (nrow(top_ct) > 0L) {
    print(top_ct[, c("rank", "pair_label", "total_score", "score_share", "relative_score", "n_axes"), drop = FALSE], row.names = FALSE)
  } else {
    cat("  (none)\n")
  }
  invisible(list(lr_axes = top_lr, celltype_pairs = top_ct))
}
