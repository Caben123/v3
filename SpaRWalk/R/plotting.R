# Okabe-Ito colorblind-safe palette used across SpaRWalk publication figures
.sparwalk_okabe_ito <- function(n) {
  base_cols <- c(
    "#009E73", # bluish green
    "#D55E00", # vermilion
    "#0072B2", # blue
    "#E69F00", # orange
    "#CC79A7", # reddish purple
    "#56B4E9", # sky blue
    "#F0E442", # yellow
    "#332288", # indigo
    "#882255", # wine
    "#44AA99"  # teal
  )
  if (n <= length(base_cols)) {
    base_cols[seq_len(n)]
  } else {
    grDevices::colorRampPalette(base_cols)(n)
  }
}

# CellChat-style refined Spectral palette (matching Supplementary Fig. S3/S4B)
.sparwalk_bubble_palette <- c(
  "#3B4CC0", "#3D85A8", "#74C476", "#EFE888", "#F48C42", "#C91D2C", "#7A0026"
)

#' Plot Spatial Slice Mapping (Cell Types and Spot Communication Scores)
#'
#' Visualizes pre-treatment spatial architecture alongside SpaRWalk predicted
#' spot-level communication change scores, matching Figure 3A style. Supports
#' pure coordinate spot maps (works for any spatial platform) and optional
#' Visium H&E tissue image overlay when `spatial_dir` is provided.
#'
#' @param result A `sparwalk_result` (or `st_mirank_v3_result`) object.
#' @param metric Panels to display: `"both"` (Cell types + Spot send score,
#'   default), `"all"` (Cell types + Send + Recv), `"send"`, `"recv"`, or
#'   `"celltype"`.
#' @param point_size Optional numeric spot point size. Automatically scaled to
#'   spot count when `NULL`.
#' @param palette Optional named character vector of cell-type colors.
#' @param spatial_dir Optional path to a Visium `spatial/` directory containing
#'   `tissue_hires_image.png` and `scalefactors_json.json` for H&E overlay.
#' @param title Optional overall title.
#'
#' @return A `ggplot` or `patchwork` object.
#' @export
plot_spatial_mapping <- function(result,
                                 metric = c("both", "all", "send", "recv", "celltype"),
                                 point_size = NULL,
                                 palette = NULL,
                                 spatial_dir = NULL,
                                 title = NULL) {
  metric <- match.arg(metric)
  df <- get_spatial_mapping_data(result)
  n_spots <- nrow(df)

  if (is.null(point_size)) {
    point_size <- if (n_spots <= 200L) 3.2 else if (n_spots <= 800L) 1.9 else 1.1
  }

  sample_id <- as.character(result$target_info$sample_id %||% "Sample")
  target <- as.character(result$target_info$drug_target %||% "")
  if (is.null(title)) {
    title <- if (nzchar(target)) {
      sprintf("%s | SpaRWalk Spatial Slice Mapping (%s)", sample_id, target)
    } else {
      sprintf("%s | SpaRWalk Spatial Slice Mapping", sample_id)
    }
  }

  # Optional H&E background layer
  bg_layer <- NULL
  xlim_use <- NULL
  ylim_use <- NULL
  if (!is.null(spatial_dir) && nzchar(spatial_dir)) {
    img_path <- file.path(spatial_dir, "tissue_hires_image.png")
    sf_path <- file.path(spatial_dir, "scalefactors_json.json")
    if (file.exists(img_path) && file.exists(sf_path) &&
        requireNamespace("png", quietly = TRUE) &&
        requireNamespace("jsonlite", quietly = TRUE)) {
      img <- png::readPNG(img_path)
      sf <- jsonlite::fromJSON(sf_path)
      hires_scale <- as.numeric(sf$tissue_hires_scalef)
      img_h <- dim(img)[1]
      img_w <- dim(img)[2]
      df$x <- df$x * hires_scale
      df$y <- img_h - df$y * hires_scale
      bg_layer <- ggplot2::annotation_raster(
        img, xmin = 0, xmax = img_w, ymin = 0, ymax = img_h, interpolate = TRUE
      )
      xlim_use <- c(0, img_w)
      ylim_use <- c(0, img_h)
    } else {
      warning("`spatial_dir` missing image/scalefactors or png/jsonlite packages; plotting coordinates only.")
    }
  }

  cts <- sort(unique(df$dominant_cell_type))
  cts_non_undef <- setdiff(cts, "Undefined")
  if (is.null(palette)) {
    cols <- stats::setNames(.sparwalk_okabe_ito(length(cts_non_undef)), cts_non_undef)
    if ("Undefined" %in% cts) cols <- c(cols, Undefined = "#D9D9D9")
  } else {
    cols <- palette
  }

  panel_theme <- ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "#D1D5DB", fill = NA, linewidth = 0.6),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 10.5, color = "#111827"),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank()
    )

  make_ct_panel <- function() {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y))
    if (!is.null(bg_layer)) p <- p + bg_layer
    p +
      ggplot2::geom_point(
        ggplot2::aes(color = .data$dominant_cell_type),
        size = point_size,
        alpha = if (is.null(bg_layer)) 0.95 else 0.78
      ) +
      ggplot2::scale_color_manual(values = cols) +
      ggplot2::coord_fixed(xlim = xlim_use, ylim = ylim_use) +
      ggplot2::labs(title = "Cell types") +
      panel_theme +
      ggplot2::guides(color = ggplot2::guide_legend(
        nrow = if (length(cts) <= 6L) 1L else 2L,
        override.aes = list(size = 3)
      ))
  }

  make_score_panel <- function(col_name, panel_title) {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y))
    if (!is.null(bg_layer)) p <- p + bg_layer
    p +
      ggplot2::geom_point(
        ggplot2::aes(color = .data[[col_name]]),
        size = point_size,
        alpha = if (is.null(bg_layer)) 0.95 else 0.82
      ) +
      ggplot2::scale_color_gradientn(
        colours = c("#F7F4F9", "#D4B9DA", "#9E9AC8", "#6A51A3", "#3F007D"),
        name = NULL
      ) +
      ggplot2::coord_fixed(xlim = xlim_use, ylim = ylim_use) +
      ggplot2::labs(title = panel_title) +
      panel_theme +
      ggplot2::theme(
        legend.position = "right",
        legend.key.height = grid::unit(0.9, "in"),
        legend.key.width = grid::unit(0.14, "in")
      )
  }

  out <- switch(
    metric,
    celltype = make_ct_panel(),
    send = make_score_panel("spot_score_send", "Spot send score"),
    recv = make_score_panel("spot_score_recv", "Spot recv score"),
    both = patchwork::wrap_plots(
      make_ct_panel(),
      make_score_panel("spot_score_send", "Spot send score"),
      nrow = 1L
    ),
    all = patchwork::wrap_plots(
      make_ct_panel(),
      make_score_panel("spot_score_send", "Spot send score"),
      make_score_panel("spot_score_recv", "Spot recv score"),
      nrow = 1L
    )
  )

  if (inherits(out, "patchwork")) {
    out <- out + patchwork::plot_annotation(
      title = title,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 11.5, hjust = 0.5, color = "#111827")
      )
    )
  } else {
    out <- out + ggplot2::labs(title = title)
  }
  out
}

#' Plot Ligand-Receptor Communication Axis Ranking
#'
#' Displays the top-ranked LR communication axes as a horizontal bar chart
#' ordered from rank 1 at the top, distinguishing target-direct vs.
#' network-propagated axes.
#'
#' @param result A `sparwalk_result` (or `st_mirank_v3_result`) object.
#' @param by Ranking metric: `"relative"` (default) or `"absolute"`.
#' @param top_n Number of top axes to display (default `15L`).
#' @param exclude_target Logical; exclude target-direct axes (default `FALSE`).
#' @param title Optional plot title.
#'
#' @return A `ggplot` object.
#' @export
plot_lr_ranking <- function(result,
                            by = c("relative", "absolute"),
                            top_n = 15L,
                            exclude_target = FALSE,
                            title = NULL) {
  by <- match.arg(by)
  df <- rank_lr_axes(result, by = by, top_n = top_n, exclude_target = exclude_target)
  if (nrow(df) == 0L) {
    stop("No LR communication axes available to plot.")
  }

  df$axis_label <- factor(df$axis_label, levels = rev(unique(df$axis_label)))
  df$axis_group <- ifelse(df$is_target_direct, "Target-direct", "Propagated")
  y_col <- if (identical(by, "relative")) "relative_score" else "score"
  x_lab <- if (identical(by, "relative")) {
    "Predicted relative change (|Pert - Base| / Base)"
  } else {
    "Predicted absolute change score"
  }

  target <- as.character(result$target_info$drug_target %||% "")
  if (is.null(title)) {
    title <- sprintf(
      "Top-%d LR Communication Axes (%s%s)",
      nrow(df),
      if (identical(by, "relative")) "Relative ranking" else "Absolute ranking",
      if (nzchar(target)) paste0(", ", target) else ""
    )
  }

  ggplot2::ggplot(df, ggplot2::aes(x = .data[[y_col]], y = .data$axis_label, fill = .data$axis_group)) +
    ggplot2::geom_col(width = 0.72, color = "#222222", linewidth = 0.25) +
    ggplot2::scale_fill_manual(
      values = c("Target-direct" = "#D55E00", "Propagated" = "#0072B2"),
      name = "Axis type"
    ) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
    ggplot2::labs(title = title, x = x_lab, y = NULL) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 11, color = "#111827"),
      axis.text.y = ggplot2::element_text(color = "#111827", size = 9),
      axis.text.x = ggplot2::element_text(color = "#222222", size = 9),
      legend.position = "top",
      legend.title = ggplot2::element_text(face = "bold", size = 9)
    )
}

#' Plot Directed Cell-Type-Pair Communication Ranking (`sender -> receiver`)
#'
#' Visualizes directed cell-type-pair communication (`sender -> receiver`).
#' Defaults to a publication-style directed chord diagram (`type = "chord"`,
#' matching Figure 3F using Okabe-Ito cell-type colors, outer sector arcs, and
#' directed sender-to-receiver arrows via `circlize`), and also supports a
#' `Sender x Receiver` heatmap (`type = "heatmap"`) or ranked bar chart
#' (`type = "bar"`).
#'
#' @param result A `sparwalk_result` (or `st_mirank_v3_result`) object.
#' @param metric Metric to display: `"score"` (default), `"score_share"`, or
#'   `"relative_score"`.
#' @param type Visualization type: `"chord"` (default, Figure 3 directed chord
#'   diagram), `"heatmap"`, or `"bar"`.
#' @param top_n_pairs Number of top pairs shown when `type = "bar"` (default
#'   `15L`).
#' @param exclude_target Logical; exclude target-direct axes before aggregating
#'   (default `FALSE`).
#' @param palette Optional named character vector of cell-type colors (defaults
#'   to Okabe-Ito palette matching `plot_spatial_mapping()`).
#' @param title Optional plot title.
#'
#' @return For `type = "chord"`, draws the directed chord diagram on the active
#'   graphics device and invisibly returns the `sender x receiver` matrix (falls
#'   back to a `ggplot` heatmap if `circlize` is not installed). For `"heatmap"`
#'   and `"bar"`, returns a `ggplot` object.
#' @export
plot_celltype_communication <- function(result,
                                        metric = c("score", "score_share", "relative_score"),
                                        type = c("chord", "heatmap", "bar"),
                                        top_n_pairs = 15L,
                                        exclude_target = FALSE,
                                        palette = NULL,
                                        title = NULL) {
  metric <- match.arg(metric)
  type <- match.arg(type)

  rank_by <- if (identical(metric, "score_share")) "score" else metric
  df <- rank_celltype_pairs(result, by = rank_by, exclude_target = exclude_target)
  if (nrow(df) == 0L) {
    stop("No cell-type-pair communication scores available to plot.")
  }

  val_col <- switch(
    metric,
    score = "total_score",
    score_share = "score_share",
    relative_score = "relative_score"
  )
  metric_label <- switch(
    metric,
    score = "Total change score",
    score_share = "Share of total change",
    relative_score = "Relative change"
  )

  if (identical(type, "chord")) {
    if (!requireNamespace("circlize", quietly = TRUE)) {
      warning("Package 'circlize' is not installed; falling back to heatmap display.")
      type <- "heatmap"
    } else {
      mat <- rank_celltype_pairs(
        result,
        by = rank_by,
        exclude_target = exclude_target,
        return_matrix = TRUE
      )
      if (identical(metric, "score_share") && sum(mat, na.rm = TRUE) > 0) {
        mat <- mat / sum(mat, na.rm = TRUE)
      }
      # Order sectors by total outgoing + incoming activity (largest first)
      ct_activity <- rowSums(mat, na.rm = TRUE) + colSums(mat, na.rm = TRUE)
      keep_ct <- names(ct_activity)[ct_activity > 0]
      if (length(keep_ct) == 0L) keep_ct <- rownames(mat)
      sector_order <- keep_ct[order(-ct_activity[keep_ct], keep_ct)]
      mat_use <- mat[sector_order, sector_order, drop = FALSE]

      all_cts <- sort(unique(rownames(mat)))
      if (is.null(palette)) {
        grid_cols <- stats::setNames(.sparwalk_okabe_ito(length(all_cts)), all_cts)
      } else {
        grid_cols <- palette
      }
      grid_cols <- grid_cols[sector_order]

      sample_id <- as.character(result$target_info$sample_id %||% "Sample")
      target <- as.character(result$target_info$drug_target %||% "")
      if (is.null(title)) {
        title <- if (nzchar(target)) {
          sprintf("%s | Directed cell-type communication (%s)", sample_id, target)
        } else {
          sprintf("%s | Directed cell-type communication", sample_id)
        }
      }

      old_par <- graphics::par(no.readonly = TRUE)
      on.exit(graphics::par(old_par), add = TRUE)
      graphics::par(mar = c(1, 1, 2.4, 1))

      circlize::circos.clear()
      on.exit(circlize::circos.clear(), add = TRUE)
      circlize::circos.par(
        start.degree = 90,
        gap.after = rep(6, length(sector_order)),
        track.margin = c(0.01, 0.01),
        canvas.xlim = c(-1.18, 1.18),
        canvas.ylim = c(-1.18, 1.18)
      )
      circlize::chordDiagram(
        x = mat_use,
        order = sector_order,
        grid.col = grid_cols,
        transparency = 0.36,
        directional = 1,
        direction.type = c("diffHeight", "arrows"),
        diffHeight = circlize::mm_h(3),
        link.arr.type = "big.arrow",
        link.sort = TRUE,
        link.largest.ontop = TRUE,
        annotationTrack = "grid",
        annotationTrackHeight = circlize::mm_h(4.2),
        preAllocateTracks = list(track.height = 0.16)
      )
      circlize::circos.trackPlotRegion(
        track.index = 1,
        panel.fun = function(x, y) {
          xlim <- circlize::get.cell.meta.data("xlim")
          ylim <- circlize::get.cell.meta.data("ylim")
          sector_name <- circlize::get.cell.meta.data("sector.index")
          circlize::circos.text(
            x = mean(xlim),
            y = ylim[1] + 0.35,
            labels = sector_name,
            facing = "clockwise",
            niceFacing = TRUE,
            adj = c(0, 0.5),
            cex = 0.92,
            col = "#111827",
            font = 1
          )
        },
        bg.border = NA
      )
      graphics::title(main = title, cex.main = 1.0, col.main = "#111827", font.main = 2)
      return(invisible(mat_use))
    }
  }

  if (identical(type, "bar")) {
    df_top <- utils::head(df, as.integer(top_n_pairs))
    df_top$pair_label <- factor(df_top$pair_label, levels = rev(df_top$pair_label))
    if (is.null(title)) {
      title <- sprintf("Top-%d Directed Cell-Type Pairs (Sender -> Receiver)", nrow(df_top))
    }
    return(
      ggplot2::ggplot(df_top, ggplot2::aes(x = .data[[val_col]], y = .data$pair_label)) +
        ggplot2::geom_col(fill = "#0072B2", color = "#222222", linewidth = 0.25, width = 0.72) +
        ggplot2::scale_x_continuous(
          expand = ggplot2::expansion(mult = c(0, 0.08)),
          labels = if (identical(metric, "score_share")) scales::percent_format(accuracy = 1) else scales::label_number()
        ) +
        ggplot2::labs(title = title, x = metric_label, y = NULL) +
        ggplot2::theme_classic(base_size = 10) +
        ggplot2::theme(
          plot.title = ggplot2::element_text(face = "bold", size = 11, color = "#111827"),
          axis.text.y = ggplot2::element_text(color = "#111827", size = 9)
        )
    )
  }

  cts <- sort(unique(c(df$sender_cell_type, df$receiver_cell_type)))
  grid_df <- expand.grid(
    sender_cell_type = cts,
    receiver_cell_type = cts,
    stringsAsFactors = FALSE
  )
  grid_df <- merge(
    grid_df,
    df[, c("sender_cell_type", "receiver_cell_type", val_col), drop = FALSE],
    by = c("sender_cell_type", "receiver_cell_type"),
    all.x = TRUE
  )
  grid_df[[val_col]][is.na(grid_df[[val_col]])] <- 0
  grid_df$sender_cell_type <- factor(grid_df$sender_cell_type, levels = rev(cts))
  grid_df$receiver_cell_type <- factor(grid_df$receiver_cell_type, levels = cts)
  grid_df$label_txt <- if (identical(metric, "score_share")) {
    sprintf("%.1f%%", 100 * grid_df[[val_col]])
  } else {
    sprintf("%.3g", grid_df[[val_col]])
  }

  if (is.null(title)) {
    title <- "Directed Cell-Type Communication (Rows = Sender, Cols = Receiver)"
  }

  ggplot2::ggplot(
    grid_df,
    ggplot2::aes(x = .data$receiver_cell_type, y = .data$sender_cell_type, fill = .data[[val_col]])
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.6) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$label_txt),
      size = 3.0,
      color = "#111827"
    ) +
    ggplot2::scale_fill_gradient(
      low = "#F7FBFF",
      high = "#0072B2",
      name = metric_label,
      labels = if (identical(metric, "score_share")) scales::percent_format(accuracy = 1) else scales::label_number()
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = "Receiver cell type", y = "Sender cell type") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 11, color = "#111827"),
      axis.text.x = ggplot2::element_text(angle = 40, hjust = 1, color = "#111827"),
      axis.text.y = ggplot2::element_text(color = "#111827"),
      axis.title = ggplot2::element_text(face = "bold", color = "#111827")
    )
}

#' Plot Supplementary-Style Communication Bubble Heatmap
#'
#' Generates a publication-grade CellChat/Supplementary-Figure-S3-style bubble
#' heatmap across top-ranked LR communication axes (rows, top-to-bottom by
#' SpaRWalk rank) and directed `Sender -> Receiver` cell-type pairs (columns,
#' grouped by sender with alternating light background bands and vertical dashed
#' dividers).
#'
#' Two display modes are provided:
#' - `mode = "base_pert"` (default): Side-by-side `Base` (Okabe-Ito blue) and
#'   `Pert` (Okabe-Ito vermilion) columns for each directed cell-type pair,
#'   directly mirroring Supplementary Figure S3/S4B. Bubble color encodes
#'   communication signal strength (`base_signal` / `pert_signal`) on the
#'   refined 7-stop Spectral colormap; bubbles use a uniform fixed size by
#'   default (`size_by = "fixed"`, matching Supplementary Figure S4B) so color
#'   cleanly conveys strength without visual distortion from target-direct axes.
#' - `mode = "change"`: One column per directed `Sender -> Receiver` pair,
#'   where bubble color encodes absolute change (`score`).
#'
#' @param result A `sparwalk_result` (or `st_mirank_v3_result`) object.
#' @param top_n_axes Number of top LR axes to display (default `20L`).
#' @param top_n_pairs Number of top directed cell-type pairs to display
#'   (default `15L`).
#' @param rank_by Ranking criterion used to select top LR axes: `"relative"`
#'   (default) or `"absolute"`.
#' @param mode `"base_pert"` (default, paired Base vs. Pert columns) or
#'   `"change"` (single change column per cell-type pair).
#' @param size_by Bubble sizing mode: `"fixed"` (default, uniform bubble size
#'   matching Supplementary Fig. S4B where color encodes intensity) or
#'   `"relative"` (scale bubble size by `relative_score`).
#' @param bubble_size Uniform point size when `size_by = "fixed"` (default
#'   `4.2`).
#' @param exclude_target Logical; exclude target-direct axes (default `FALSE`).
#' @param axes Optional character vector of specific `axis_id` values to plot.
#' @param pairs Optional character vector of `"Sender -> Receiver"` labels to
#'   plot.
#' @param min_signal Minimum positive signal threshold to draw a bubble
#'   (default `0`).
#' @param title Optional plot title.
#'
#' @return A `ggplot` object.
#' @export
plot_communication_bubble <- function(result,
                                      top_n_axes = 20L,
                                      top_n_pairs = 15L,
                                      rank_by = c("relative", "absolute"),
                                      mode = c("base_pert", "change"),
                                      size_by = c("fixed", "relative"),
                                      bubble_size = 4.2,
                                      exclude_target = FALSE,
                                      axes = NULL,
                                      pairs = NULL,
                                      min_signal = 0,
                                      title = NULL) {
  rank_by <- match.arg(rank_by)
  mode <- match.arg(mode)
  size_by <- match.arg(size_by)

  ps <- result$pair_scores
  if (is.null(ps) || nrow(ps) == 0L) {
    stop("`result$pair_scores` is empty; cannot plot communication bubble heatmap.")
  }
  ps <- as.data.frame(ps, stringsAsFactors = FALSE)

  # Select axes
  ranked_axes <- rank_lr_axes(
    result,
    by = rank_by,
    top_n = if (is.null(axes)) as.integer(top_n_axes) else NULL,
    exclude_target = exclude_target
  )
  if (!is.null(axes)) {
    ranked_axes <- ranked_axes[ranked_axes$axis_id %in% axes, , drop = FALSE]
  }
  if (nrow(ranked_axes) == 0L) {
    stop("No LR axes matched the selection criteria for bubble heatmap.")
  }
  axis_ids <- ranked_axes$axis_id
  axis_labels <- ranked_axes$axis_label

  # Select directed cell-type pairs and group cleanly by Sender
  ranked_pairs <- rank_celltype_pairs(
    result,
    by = "score",
    top_n = if (is.null(pairs)) as.integer(top_n_pairs) else NULL,
    exclude_target = exclude_target
  )
  if (!is.null(pairs)) {
    ranked_pairs <- ranked_pairs[ranked_pairs$pair_label %in% pairs, , drop = FALSE]
  }
  if (nrow(ranked_pairs) == 0L) {
    stop("No directed cell-type pairs matched the selection criteria.")
  }
  ranked_pairs <- ranked_pairs[order(ranked_pairs$sender_cell_type, ranked_pairs$receiver_cell_type), , drop = FALSE]
  pair_order <- ranked_pairs$pair_label
  n_pairs <- length(pair_order)

  ps$pair_label <- paste0(ps$sender_cell_type, " -> ", ps$receiver_cell_type)
  ps_sub <- ps[ps$axis_id %in% axis_ids & ps$pair_label %in% pair_order, , drop = FALSE]
  if (nrow(ps_sub) == 0L) {
    stop("No non-empty interactions found for the selected axes and cell-type pairs.")
  }

  label_map <- stats::setNames(axis_labels, axis_ids)
  ps_sub$axis_label <- unname(label_map[ps_sub$axis_id])

  sample_id <- as.character(result$target_info$sample_id %||% "Sample")
  target <- as.character(result$target_info$drug_target %||% "")

  if (identical(mode, "base_pert")) {
    col_levels <- unlist(lapply(pair_order, function(pl) {
      c(paste0(pl, " (Base)"), paste0(pl, " (Pert)"))
    }), use.names = FALSE)

    df_base <- data.frame(
      axis_label = ps_sub$axis_label,
      pair_label = ps_sub$pair_label,
      condition = "Base",
      col_label = paste0(ps_sub$pair_label, " (Base)"),
      signal = as.numeric(ps_sub$base_signal),
      rel_change = as.numeric(ps_sub$relative_score),
      stringsAsFactors = FALSE
    )
    df_pert <- data.frame(
      axis_label = ps_sub$axis_label,
      pair_label = ps_sub$pair_label,
      condition = "Pert",
      col_label = paste0(ps_sub$pair_label, " (Pert)"),
      signal = as.numeric(ps_sub$pert_signal),
      rel_change = as.numeric(ps_sub$relative_score),
      stringsAsFactors = FALSE
    )
    plot_df <- rbind(df_base, df_pert)
    plot_df <- plot_df[is.finite(plot_df$signal) & plot_df$signal > min_signal, , drop = FALSE]
    if (nrow(plot_df) == 0L) {
      stop("No positive Base/Pert signals to display above `min_signal`.")
    }

    plot_df$x_pos <- match(plot_df$col_label, col_levels)
    plot_df$y_pos <- match(plot_df$axis_label, rev(axis_labels))

    # Alternating pair bands & vertical dashed dividers (matching SuppFig S4B)
    band_idx <- seq_len(n_pairs)
    band_df <- data.frame(
      xmin = 2 * band_idx - 1.5,
      xmax = 2 * band_idx + 0.5,
      is_odd = (band_idx %% 2L) == 0L
    )
    band_df <- band_df[band_df$is_odd, , drop = FALSE]
    div_x <- if (n_pairs > 1L) (2 * seq_len(n_pairs - 1L) + 0.5) else numeric(0)

    vmax <- as.numeric(stats::quantile(plot_df$signal, probs = 0.99, na.rm = TRUE, names = FALSE))
    if (!is.finite(vmax) || vmax <= 0) vmax <- max(plot_df$signal, na.rm = TRUE)
    plot_df$signal_capped <- pmin(plot_df$signal, vmax)

    x_colors <- ifelse(grepl("\\(Base\\)$", col_levels), "#0072B2", "#D55E00")
    if (is.null(title)) {
      title <- sprintf(
        "%s | Spatial Communication Bubble Heatmap (%s: Base vs. Pert)",
        sample_id,
        if (nzchar(target)) target else "SpaRWalk"
      )
    }

    p <- ggplot2::ggplot()
    if (nrow(band_df) > 0L) {
      p <- p + ggplot2::geom_rect(
        data = band_df,
        ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = -Inf, ymax = Inf),
        fill = "#F8FAFC",
        inherit.aes = FALSE
      )
    }
    if (length(div_x) > 0L) {
      p <- p + ggplot2::geom_vline(
        xintercept = div_x,
        color = "#CBD5E1",
        linewidth = 0.45,
        linetype = "dashed"
      )
    }
    p <- p +
      ggplot2::geom_hline(
        yintercept = seq_along(axis_labels),
        color = "#F1F5F9",
        linewidth = 0.4
      )
    if (identical(size_by, "fixed")) {
      p <- p +
        ggplot2::geom_point(
          data = plot_df,
          ggplot2::aes(
            x = .data$x_pos,
            y = .data$y_pos,
            fill = .data$signal_capped
          ),
          shape = 21,
          size = bubble_size,
          color = "#222222",
          stroke = 0.32
        )
    } else {
      p <- p +
        ggplot2::geom_point(
          data = plot_df,
          ggplot2::aes(
            x = .data$x_pos,
            y = .data$y_pos,
            fill = .data$signal_capped,
            size = .data$rel_change
          ),
          shape = 21,
          color = "#222222",
          stroke = 0.32
        ) +
        ggplot2::scale_size_continuous(
          range = c(2.0, 5.8),
          name = "Relative\nChange"
        )
    }
    p <- p +
      ggplot2::scale_fill_gradientn(
        colours = .sparwalk_bubble_palette,
        limits = c(0, vmax),
        name = "Commun.\nSignal"
      ) +
      ggplot2::scale_x_continuous(
        breaks = seq_along(col_levels),
        labels = col_levels,
        limits = c(0.45, length(col_levels) + 0.55),
        expand = c(0, 0)
      ) +
      ggplot2::scale_y_continuous(
        breaks = seq_along(axis_labels),
        labels = rev(axis_labels),
        limits = c(0.35, length(axis_labels) + 0.65),
        expand = c(0, 0)
      ) +
      ggplot2::labs(title = title, x = NULL, y = NULL) +
      ggplot2::theme_bw(base_size = 9.5) +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(color = "#222222", linewidth = 0.8),
        plot.title = ggplot2::element_text(face = "bold", size = 11, color = "#111827"),
        axis.text.y = ggplot2::element_text(color = "#111827", size = 8.5),
        axis.text.x = suppressWarnings(ggplot2::element_text(
          angle = 48,
          hjust = 1,
          vjust = 1,
          size = 8.2,
          color = x_colors
        )),
        legend.title = ggplot2::element_text(face = "bold", size = 8.8),
        legend.text = ggplot2::element_text(size = 8.2)
      )
    return(p)
  }

  # mode == "change" (single column per directed Sender -> Receiver pair)
  plot_df <- ps_sub[is.finite(ps_sub$score) & ps_sub$score > min_signal, , drop = FALSE]
  if (nrow(plot_df) == 0L) {
    stop("No positive change scores to display above `min_signal`.")
  }
  plot_df$x_pos <- match(plot_df$pair_label, pair_order)
  plot_df$y_pos <- match(plot_df$axis_label, rev(axis_labels))

  vmax <- as.numeric(stats::quantile(plot_df$score, probs = 0.99, na.rm = TRUE, names = FALSE))
  if (!is.finite(vmax) || vmax <= 0) vmax <- max(plot_df$score, na.rm = TRUE)
  plot_df$score_capped <- pmin(plot_df$score, vmax)

  if (is.null(title)) {
    title <- sprintf(
      "%s | Spatial Communication Change Bubble Heatmap (%s)",
      sample_id,
      if (nzchar(target)) target else "SpaRWalk"
    )
  }

  p_ch <- ggplot2::ggplot(plot_df) +
    ggplot2::geom_hline(
      yintercept = seq_along(axis_labels),
      color = "#F1F5F9",
      linewidth = 0.4
    ) +
    ggplot2::geom_vline(
      xintercept = seq_along(pair_order),
      color = "#F1F5F9",
      linewidth = 0.4
    )
  if (identical(size_by, "fixed")) {
    p_ch <- p_ch +
      ggplot2::geom_point(
        ggplot2::aes(
          x = .data$x_pos,
          y = .data$y_pos,
          fill = .data$score_capped
        ),
        shape = 21,
        size = bubble_size,
        color = "#222222",
        stroke = 0.32
      )
  } else {
    p_ch <- p_ch +
      ggplot2::geom_point(
        ggplot2::aes(
          x = .data$x_pos,
          y = .data$y_pos,
          fill = .data$score_capped,
          size = .data$relative_score
        ),
        shape = 21,
        color = "#222222",
        stroke = 0.32
      ) +
      ggplot2::scale_size_continuous(
        range = c(2.0, 6.0),
        name = "Relative\nChange"
      )
  }
  p_ch +
    ggplot2::scale_fill_gradientn(
      colours = .sparwalk_bubble_palette,
      limits = c(0, vmax),
      name = "Change\nScore"
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq_along(pair_order),
      labels = pair_order,
      limits = c(0.45, length(pair_order) + 0.55),
      expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq_along(axis_labels),
      labels = rev(axis_labels),
      limits = c(0.35, length(axis_labels) + 0.65),
      expand = c(0, 0)
    ) +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = 9.5) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "#222222", linewidth = 0.8),
      plot.title = ggplot2::element_text(face = "bold", size = 11, color = "#111827"),
      axis.text.y = ggplot2::element_text(color = "#111827", size = 8.5),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 8.4, color = "#111827"),
      legend.title = ggplot2::element_text(face = "bold", size = 8.8),
      legend.text = ggplot2::element_text(size = 8.2)
    )
}
