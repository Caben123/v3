#' Format Ligand-Receptor Axis Label
#'
#' Formats ligand and receptor gene/complex names consistently with SpaRWalk
#' publication figures (using `+` inside parentheses for multi-subunit
#' complexes, e.g. `MIF - (CD44+CD74)`).
#'
#' @param ligand Character vector of ligand names or `|`-delimited subunits.
#' @param receptor Character vector of receptor names or `|`-delimited subunits.
#' @param sep Separator between ligand and receptor (default `" - "`).
#'
#' @return Character vector of formatted axis labels.
#' @export
format_axis_label <- function(ligand, receptor, sep = " - ") {
  fmt_side <- function(x) {
    vapply(as.character(x), function(item) {
      parts <- unlist(strsplit(item, "[|_+]", perl = TRUE))
      parts <- parts[nzchar(parts)]
      if (length(parts) > 1L) {
        paste0("(", paste(parts, collapse = "+"), ")")
      } else if (length(parts) == 1L) {
        parts[[1]]
      } else {
        item
      }
    }, character(1), USE.NAMES = FALSE)
  }
  paste0(fmt_side(ligand), sep, fmt_side(receptor))
}

#' Extract Spatial Slice Mapping Data per Spot
#'
#' Combines spatial coordinates, dominant cell-type annotation from the
#' deconvolution proportion matrix, and spot-level sender/receiver communication
#' change scores into a tidy data.frame for mapping and export.
#'
#' @param result A `sparwalk_result` (or `st_mirank_v3_result`) object.
#' @param lower_quantile Lower quantile for robust square-root display scaling
#'   (default `0.02`).
#' @param upper_quantile Upper quantile for robust square-root display scaling
#'   (default `0.98`).
#'
#' @return A `data.frame` with one row per spatial spot.
#' @export
get_spatial_mapping_data <- function(result,
                                     lower_quantile = 0.02,
                                     upper_quantile = 0.98) {
  if (is.null(result$spot_coords) || ncol(result$spot_coords) < 2L) {
    stop("`result$spot_coords` must contain at least two coordinate columns.")
  }
  coords <- as.matrix(result$spot_coords)
  spots <- rownames(coords)
  if (is.null(spots) || any(!nzchar(spots))) {
    spots <- paste0("spot_", seq_len(nrow(coords)))
    rownames(coords) <- spots
  }

  send_vec <- as.numeric(result$spot_scores_send[spots])
  recv_vec <- as.numeric(result$spot_scores_recv[spots])
  send_vec[!is.finite(send_vec)] <- 0
  recv_vec[!is.finite(recv_vec)] <- 0

  dom_ct <- rep("Undefined", length(spots))
  dom_prop <- rep(NA_real_, length(spots))
  if (!is.null(result$prop_matrix) && nrow(result$prop_matrix) > 0L) {
    prop <- as.matrix(result$prop_matrix)
    if (all(spots %in% rownames(prop))) {
      prop <- prop[spots, , drop = FALSE]
    }
    if (nrow(prop) == length(spots) && ncol(prop) > 0L) {
      max_idx <- max.col(prop, ties.method = "first")
      dom_prop <- prop[cbind(seq_len(nrow(prop)), max_idx)]
      dom_ct <- colnames(prop)[max_idx]
      dom_ct[!is.finite(dom_prop) | dom_prop <= 0] <- "Undefined"
    }
  }

  data.frame(
    spot = spots,
    x = as.numeric(coords[, 1]),
    y = as.numeric(coords[, 2]),
    dominant_cell_type = as.character(dom_ct),
    dominant_proportion = as.numeric(dom_prop),
    spot_score_send = send_vec,
    spot_score_recv = recv_vec,
    spot_score_total = send_vec + recv_vec,
    send_display = robust_sqrt_score_scale_v3(send_vec, lower_quantile, upper_quantile),
    recv_display = robust_sqrt_score_scale_v3(recv_vec, lower_quantile, upper_quantile),
    stringsAsFactors = FALSE
  )
}

#' Rank Ligand-Receptor (LR) Communication Axes
#'
#' Extracts and ranks scored ligand-receptor communication axes from a SpaRWalk
#' result by either relative change (`relative_score`, default for mechanistic
#' prioritization) or absolute change (`score`, aligned with static CCC
#' magnitude comparisons).
#'
#' @param result A `sparwalk_result` (or `st_mirank_v3_result`) object.
#' @param by Ranking criterion: `"relative"` (default) or `"absolute"`.
#' @param top_n Optional positive integer limiting the number of returned rows.
#' @param exclude_target Logical; exclude axes directly containing the perturbed
#'   drug target (`axis_source` matching `"target"`). Default `FALSE`.
#' @param eligible_only Logical; when `by = "relative"`, restrict to axes
#'   passing the baseline eligibility floor (`relative_eligible == TRUE`).
#'   Default `TRUE`.
#'
#' @return A `data.frame` of ranked LR communication axes.
#' @export
rank_lr_axes <- function(result,
                         by = c("relative", "absolute"),
                         top_n = NULL,
                         exclude_target = FALSE,
                         eligible_only = TRUE) {
  by <- match.arg(by)
  df <- result$axis_scores
  if (is.null(df) || nrow(df) == 0L) {
    return(data.frame(
      rank = integer(0),
      axis_id = character(0),
      axis_label = character(0),
      ligand = character(0),
      receptor = character(0),
      axis_source = character(0),
      is_target_direct = logical(0),
      base_signal = numeric(0),
      pert_signal = numeric(0),
      score = numeric(0),
      relative_score = numeric(0),
      rank_relative = integer(0),
      rank_absolute = integer(0),
      stringsAsFactors = FALSE
    ))
  }

  df <- as.data.frame(df, stringsAsFactors = FALSE)
  if (!"relative_eligible" %in% colnames(df)) {
    df$relative_eligible <- is.finite(df$base_signal) & df$base_signal > 0
  }
  if (!"rank_absolute" %in% colnames(df)) {
    df$rank_absolute <- rank(-df$score, ties.method = "min")
  }
  if (!"rank_relative" %in% colnames(df)) {
    df$rank_relative <- NA_integer_
    elig <- df$relative_eligible %in% TRUE
    if (any(elig)) {
      df$rank_relative[elig] <- rank(-df$relative_score[elig], ties.method = "min")
    }
  }

  df$is_target_direct <- grepl("target", as.character(df$axis_source))
  lig_col <- if ("ligand_subunits" %in% colnames(df)) df$ligand_subunits else df$ligand
  rec_col <- if ("receptor_subunits" %in% colnames(df)) df$receptor_subunits else df$receptor
  df$axis_label <- format_axis_label(lig_col, rec_col)

  if (isTRUE(exclude_target)) {
    df <- df[!df$is_target_direct, , drop = FALSE]
  }
  if (identical(by, "relative") && isTRUE(eligible_only)) {
    df <- df[df$relative_eligible %in% TRUE, , drop = FALSE]
  }

  if (nrow(df) == 0L) {
    df$rank <- integer(0)
    return(df)
  }

  ord <- if (identical(by, "relative")) {
    order(-df$relative_score, -df$score, df$axis_id)
  } else {
    order(-df$score, -df$relative_score, df$axis_id)
  }
  df <- df[ord, , drop = FALSE]
  df$rank <- seq_len(nrow(df))
  rownames(df) <- NULL

  keep_cols <- intersect(
    c(
      "rank", "rank_relative", "rank_absolute", "axis_id", "axis_label",
      "ligand", "receptor", "ligand_subunits", "receptor_subunits",
      "axis_source", "is_target_direct", "base_signal", "pert_signal",
      "signed_change", "score", "relative_score", "relative_eligible",
      "relative_eligible_reason"
    ),
    colnames(df)
  )
  df <- df[, keep_cols, drop = FALSE]

  if (!is.null(top_n)) {
    top_n <- as.integer(top_n)
    if (is.finite(top_n) && top_n > 0L) {
      df <- utils::head(df, top_n)
    }
  }
  df
}

#' Rank Directed Cell-Type-Pair Communication (`sender -> receiver`)
#'
#' Aggregates axis-level pair scores into directed cell-type-pair communication
#' summaries (`sender_cell_type -> receiver_cell_type`). Matrix outputs record
#' orientation explicitly (`rows = sender_cell_type, cols = receiver_cell_type`).
#'
#' @param result A `sparwalk_result` (or `st_mirank_v3_result`) object.
#' @param by Ranking metric: `"score"` (sum of absolute communication changes,
#'   default), `"relative_score"`, or `"base_signal"`.
#' @param top_n Optional positive integer limiting returned rows (ignored when
#'   `return_matrix = TRUE`).
#' @param exclude_target Logical; exclude target-direct LR axes before
#'   aggregating cell-type pairs (default `FALSE`).
#' @param return_matrix Logical; if `TRUE`, returns a numeric matrix with rows
#'   as `sender_cell_type` and columns as `receiver_cell_type` instead of a
#'   ranked table.
#'
#' @return A ranked `data.frame` with explicit `sender_cell_type`,
#'   `receiver_cell_type`, `pair_label`, `direction`, `total_score`,
#'   `score_share`, `total_base_signal`, `total_pert_signal`, `relative_score`,
#'   and `n_axes`; or a directed numeric matrix when `return_matrix = TRUE`.
#' @export
rank_celltype_pairs <- function(result,
                                by = c("score", "relative_score", "base_signal"),
                                top_n = NULL,
                                exclude_target = FALSE,
                                return_matrix = FALSE) {
  by <- match.arg(by)
  ps <- result$pair_scores
  if (is.null(ps) || nrow(ps) == 0L) {
    if (isTRUE(return_matrix)) {
      mat <- matrix(numeric(0), nrow = 0, ncol = 0)
      attr(mat, "direction") <- "rows = sender_cell_type, cols = receiver_cell_type"
      return(mat)
    }
    return(data.frame(
      rank = integer(0),
      sender_cell_type = character(0),
      receiver_cell_type = character(0),
      pair_label = character(0),
      direction = character(0),
      n_axes = integer(0),
      total_base_signal = numeric(0),
      total_pert_signal = numeric(0),
      total_score = numeric(0),
      score_share = numeric(0),
      relative_score = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  ps <- as.data.frame(ps, stringsAsFactors = FALSE)
  if (isTRUE(exclude_target) && "axis_source" %in% colnames(ps)) {
    ps <- ps[!grepl("target", as.character(ps$axis_source)), , drop = FALSE]
  }
  if (nrow(ps) == 0L) {
    return(rank_celltype_pairs(
      list(pair_scores = ps),
      by = by,
      top_n = top_n,
      exclude_target = FALSE,
      return_matrix = return_matrix
    ))
  }

  agg <- ps %>%
    dplyr::group_by(sender_cell_type, receiver_cell_type) %>%
    dplyr::summarise(
      n_axes = as.integer(dplyr::n_distinct(axis_id)),
      total_base_signal = sum(base_signal, na.rm = TRUE),
      total_pert_signal = sum(pert_signal, na.rm = TRUE),
      total_score = sum(score, na.rm = TRUE),
      raw_base_sum = sum(raw_base_signal, na.rm = TRUE),
      raw_score_sum = sum(raw_score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    as.data.frame(stringsAsFactors = FALSE)

  grand_score <- sum(agg$total_score, na.rm = TRUE)
  agg$score_share <- if (is.finite(grand_score) && grand_score > 0) {
    agg$total_score / grand_score
  } else {
    0
  }
  agg$relative_score <- agg$raw_score_sum / (agg$raw_base_sum + 1e-12)
  agg$pair_label <- paste0(agg$sender_cell_type, " -> ", agg$receiver_cell_type)
  agg$direction <- "sender -> receiver"

  if (isTRUE(return_matrix)) {
    cts <- sort(unique(c(
      colnames(result$prop_matrix %||% matrix(nrow = 0, ncol = 0)),
      agg$sender_cell_type,
      agg$receiver_cell_type
    )))
    mat <- matrix(0, nrow = length(cts), ncol = length(cts), dimnames = list(cts, cts))
    val_col <- switch(
      by,
      score = "total_score",
      relative_score = "relative_score",
      base_signal = "total_base_signal"
    )
    for (i in seq_len(nrow(agg))) {
      mat[agg$sender_cell_type[[i]], agg$receiver_cell_type[[i]]] <- agg[[val_col]][[i]]
    }
    attr(mat, "direction") <- "rows = sender_cell_type, cols = receiver_cell_type"
    attr(mat, "metric") <- by
    return(mat)
  }

  sort_col <- switch(
    by,
    score = agg$total_score,
    relative_score = agg$relative_score,
    base_signal = agg$total_base_signal
  )
  agg <- agg[order(-sort_col, -agg$total_score, agg$sender_cell_type, agg$receiver_cell_type), , drop = FALSE]
  agg$rank <- seq_len(nrow(agg))
  rownames(agg) <- NULL
  agg <- agg[, c(
    "rank", "sender_cell_type", "receiver_cell_type", "pair_label", "direction",
    "n_axes", "total_base_signal", "total_pert_signal", "total_score",
    "score_share", "relative_score"
  ), drop = FALSE]

  if (!is.null(top_n)) {
    top_n <- as.integer(top_n)
    if (is.finite(top_n) && top_n > 0L) {
      agg <- utils::head(agg, top_n)
    }
  }
  agg
}
