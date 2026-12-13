#' Export All Core SpaRWalk Outputs (Tables & Figures)
#'
#' Writes all four core SpaRWalk deliverables to `out_dir` in a standardized
#' layout:
#' 1. Spatial slice mapping (`spatial_spot_mapping.csv` and
#'    `01_spatial_slice_mapping.{png,pdf}`)
#' 2. Ligand-receptor communication axis ranking (`lr_axis_ranking.csv` and
#'    `02_lr_axis_ranking.{png,pdf}`)
#' 3. Directed cell-type-pair communication ranking (`sender -> receiver`:
#'    `celltype_pair_ranking.csv`, `celltype_pair_matrix_sender_by_receiver.csv`,
#'    and `03_celltype_communication_ranking.{png,pdf}`)
#' 4. Supplementary-style communication bubble heatmap
#'    (`04_communication_bubble_heatmap.{png,pdf}`)
#'
#' @param result A `sparwalk_result` object returned by `run_sparwalk()`.
#' @param out_dir Destination directory (created if absent).
#' @param prefix Optional filename prefix (defaults to `<sample_id>_<drug_target>`).
#' @param top_n_axes Number of top LR axes displayed in ranking & bubble figures
#'   (default `20L`).
#' @param top_n_pairs Number of top directed cell-type pairs displayed in the
#'   bubble heatmap (default `15L`).
#' @param rank_by Primary LR ranking metric: `"relative"` (default) or
#'   `"absolute"`.
#' @param bubble_mode Bubble heatmap mode: `"base_pert"` (default) or
#'   `"change"`.
#' @param exclude_target Logical; exclude target-direct axes from ranking plots
#'   and bubble heatmap (default `FALSE`).
#' @param spatial_dir Optional Visium `spatial/` directory for H&E overlay.
#' @param save_rds Logical; save the full `sparwalk_result` RDS object
#'   (default `TRUE`).
#' @param dpi Resolution for PNG figures (default `300`).
#'
#' @return Invisibly returns a named list of written file paths.
#' @export
export_sparwalk_outputs <- function(result,
                                    out_dir,
                                    prefix = NULL,
                                    top_n_axes = 20L,
                                    top_n_pairs = 15L,
                                    rank_by = c("relative", "absolute"),
                                    bubble_mode = c("base_pert", "change"),
                                    exclude_target = FALSE,
                                    spatial_dir = NULL,
                                    save_rds = TRUE,
                                    dpi = 300) {
  rank_by <- match.arg(rank_by)
  bubble_mode <- match.arg(bubble_mode)

  tab_dir <- file.path(out_dir, "tables")
  fig_dir <- file.path(out_dir, "figures")
  dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  sample_id <- as.character(result$target_info$sample_id %||% "sample")
  target <- as.character(result$target_info$drug_target %||% "target")
  if (is.null(prefix) || !nzchar(prefix)) {
    prefix <- paste0(
      gsub("[^A-Za-z0-9_-]+", "_", sample_id),
      "_",
      gsub("[^A-Za-z0-9_-]+", "_", target)
    )
  }

  files <- list()

  # ---- 1. Core tables ----
  spatial_df <- get_spatial_mapping_data(result)
  files$spatial_table <- file.path(tab_dir, paste0(prefix, "_spatial_spot_mapping.csv"))
  utils::write.csv(spatial_df, files$spatial_table, row.names = FALSE)

  lr_df <- rank_lr_axes(result, by = rank_by, exclude_target = FALSE, eligible_only = FALSE)
  files$lr_ranking_table <- file.path(tab_dir, paste0(prefix, "_lr_axis_ranking.csv"))
  utils::write.csv(lr_df, files$lr_ranking_table, row.names = FALSE)

  ct_df <- rank_celltype_pairs(result, by = "score", exclude_target = FALSE)
  files$celltype_ranking_table <- file.path(tab_dir, paste0(prefix, "_celltype_pair_ranking.csv"))
  utils::write.csv(ct_df, files$celltype_ranking_table, row.names = FALSE)

  ct_mat <- rank_celltype_pairs(result, by = "score", exclude_target = FALSE, return_matrix = TRUE)
  files$celltype_matrix_table <- file.path(tab_dir, paste0(prefix, "_celltype_pair_matrix_sender_by_receiver.csv"))
  utils::write.csv(
    cbind(sender_cell_type = rownames(ct_mat), as.data.frame(ct_mat, check.names = FALSE)),
    files$celltype_matrix_table,
    row.names = FALSE
  )

  if (!is.null(result$pair_scores) && nrow(result$pair_scores) > 0L) {
    files$pair_axis_table <- file.path(tab_dir, paste0(prefix, "_pair_axis_scores.csv"))
    utils::write.csv(result$pair_scores, files$pair_axis_table, row.names = FALSE)
  }
  if (!is.null(result$grn_status) && nrow(result$grn_status) > 0L) {
    files$grn_status_table <- file.path(tab_dir, paste0(prefix, "_grn_status_by_celltype.csv"))
    utils::write.csv(result$grn_status, files$grn_status_table, row.names = FALSE)
  }
  if (!is.null(result$parameters)) {
    param_df <- data.frame(
      parameter = names(result$parameters),
      value = vapply(result$parameters, function(v) paste(as.character(v), collapse = ";"), character(1)),
      stringsAsFactors = FALSE
    )
    files$parameters_table <- file.path(tab_dir, paste0(prefix, "_parameters.csv"))
    utils::write.csv(param_df, files$parameters_table, row.names = FALSE)
  }

  # ---- 2. Core figures (PNG + PDF) ----
  save_dual <- function(plot_obj, stem, width, height) {
    png_path <- file.path(fig_dir, paste0(stem, ".png"))
    pdf_path <- file.path(fig_dir, paste0(stem, ".pdf"))
    ggplot2::ggsave(png_path, plot = plot_obj, width = width, height = height, dpi = dpi, bg = "white")
    ggplot2::ggsave(pdf_path, plot = plot_obj, width = width, height = height, bg = "white")
    c(png = png_path, pdf = pdf_path)
  }

  p_spatial <- plot_spatial_mapping(result, metric = "both", spatial_dir = spatial_dir)
  files$spatial_figure <- save_dual(p_spatial, paste0(prefix, "_01_spatial_slice_mapping"), width = 9.5, height = 4.6)

  if (nrow(rank_lr_axes(result, by = rank_by, exclude_target = exclude_target)) > 0L) {
    p_lr <- plot_lr_ranking(result, by = rank_by, top_n = min(15L, as.integer(top_n_axes)), exclude_target = exclude_target)
    files$lr_ranking_figure <- save_dual(p_lr, paste0(prefix, "_02_lr_axis_ranking"), width = 7.5, height = 5.2)
  }

  if (nrow(ct_df) > 0L) {
    stem_ct <- paste0(prefix, "_03_celltype_communication_ranking")
    if (requireNamespace("circlize", quietly = TRUE)) {
      png_path <- file.path(fig_dir, paste0(stem_ct, ".png"))
      pdf_path <- file.path(fig_dir, paste0(stem_ct, ".pdf"))
      grDevices::png(png_path, width = 6.5, height = 6.5, units = "in", res = dpi, bg = "white")
      tryCatch(
        plot_celltype_communication(result, metric = "score_share", type = "chord", exclude_target = exclude_target),
        finally = grDevices::dev.off()
      )
      grDevices::pdf(pdf_path, width = 6.5, height = 6.5, bg = "white")
      tryCatch(
        plot_celltype_communication(result, metric = "score_share", type = "chord", exclude_target = exclude_target),
        finally = grDevices::dev.off()
      )
      files$celltype_figure <- c(png = png_path, pdf = pdf_path)
    } else {
      p_ct <- plot_celltype_communication(result, metric = "score_share", type = "heatmap", exclude_target = exclude_target)
      files$celltype_figure <- save_dual(p_ct, stem_ct, width = 6.5, height = 5.6)
    }
  }

  if (!is.null(result$pair_scores) && nrow(result$pair_scores) > 0L) {
    p_bub <- plot_communication_bubble(
      result,
      top_n_axes = top_n_axes,
      top_n_pairs = top_n_pairs,
      rank_by = rank_by,
      mode = bubble_mode,
      exclude_target = exclude_target
    )
    n_ax_actual <- min(as.integer(top_n_axes), nrow(rank_lr_axes(result, by = rank_by, exclude_target = exclude_target)))
    n_pr_actual <- min(as.integer(top_n_pairs), nrow(ct_df))
    w_bub <- max(7.8, 2.8 + (if (identical(bubble_mode, "base_pert")) 0.48 else 0.34) * n_pr_actual)
    h_bub <- max(4.6, 2.0 + 0.28 * n_ax_actual)
    files$bubble_figure <- save_dual(p_bub, paste0(prefix, "_04_communication_bubble_heatmap"), width = w_bub, height = h_bub)
  }

  if (isTRUE(save_rds)) {
    files$rds <- file.path(out_dir, paste0(prefix, "_sparwalk_result.rds"))
    saveRDS(result, files$rds)
  }

  invisible(files)
}
