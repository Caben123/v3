test_that("locked default parameters match v4-dev benchmark (764b99f)", {
  p <- sparwalk_default_params()
  expect_equal(p$alpha, 0.3)
  expect_equal(p$beta, 0.6)
  expect_equal(p$tau, 0.3)
  expect_equal(p$k, 6L)
  expect_equal(p$bridge_top_k_tfs, 3L)
  expect_equal(p$receptor_expr_min, 0.1)
  expect_equal(p$block_efficiency, 0.8)
})

test_that("end-to-end SpaRWalk workflow produces all four core outputs", {
  ex <- make_sparwalk_example_data(seed = 20261213L)

  res <- run_sparwalk(
    st_spatial = ex$st_spatial,
    st_expression = ex$st_expression,
    sc_avg_log = ex$sc_avg_log,
    sc_st_decon = ex$sc_st_decon,
    grn_list = ex$grn_list,
    drug_target = ex$drug_target,
    perturbation_mode = ex$perturbation_mode,
    lr_database = ex$lr_database,
    bridge_nodes = ex$bridge_nodes,
    bridge_edges = ex$bridge_edges,
    sample_id = "ExampleSlice"
  )

  expect_s3_class(res, "sparwalk_result")
  expect_equal(res$parameters$alpha, 0.3)
  expect_equal(res$parameters$beta, 0.6)
  expect_equal(res$parameters$tau, 0.3)
  expect_equal(res$parameters$k, 6L)

  # 1. Spatial slice mapping data & plot
  sp_df <- get_spatial_mapping_data(res)
  expect_equal(nrow(sp_df), nrow(ex$st_spatial))
  expect_true(all(c("spot", "x", "y", "dominant_cell_type", "spot_score_send", "spot_score_recv") %in% colnames(sp_df)))
  p_sp <- plot_spatial_mapping(res, metric = "both")
  expect_true(inherits(p_sp, "ggplot") || inherits(p_sp, "patchwork"))

  # 2. LR communication axis ranking & plot
  lr_rel <- rank_lr_axes(res, by = "relative")
  lr_abs <- rank_lr_axes(res, by = "absolute")
  expect_gt(nrow(lr_rel), 0L)
  expect_gt(nrow(lr_abs), 0L)
  expect_true(all(c("rank", "axis_label", "score", "relative_score", "rank_relative", "rank_absolute") %in% colnames(lr_rel)))
  p_lr <- plot_lr_ranking(res, by = "relative", top_n = 10L)
  expect_s3_class(p_lr, "ggplot")

  # 3. Directed cell-type-pair communication ranking & matrix & plot
  ct_df <- rank_celltype_pairs(res, by = "score")
  expect_gt(nrow(ct_df), 0L)
  expect_true(all(ct_df$direction == "sender -> receiver"))
  expect_equal(sum(ct_df$score_share), 1, tolerance = 1e-6)

  ct_mat <- rank_celltype_pairs(res, by = "score", return_matrix = TRUE)
  expect_true(is.matrix(ct_mat))
  expect_equal(attr(ct_mat, "direction"), "rows = sender_cell_type, cols = receiver_cell_type")

  p_ct_hm <- plot_celltype_communication(res, metric = "score_share", type = "heatmap")
  p_ct_bar <- plot_celltype_communication(res, metric = "score", type = "bar")
  expect_s3_class(p_ct_hm, "ggplot")
  expect_s3_class(p_ct_bar, "ggplot")
  if (requireNamespace("circlize", quietly = TRUE)) {
    tmp_pdf <- tempfile(fileext = ".pdf")
    on.exit(unlink(tmp_pdf), add = TRUE)
    grDevices::pdf(tmp_pdf)
    chord_mat <- plot_celltype_communication(res, metric = "score_share", type = "chord")
    grDevices::dev.off()
    expect_true(is.matrix(chord_mat))
  }

  # 4. Supplementary-style communication bubble heatmap (fixed & relative size)
  p_bub_bp <- plot_communication_bubble(res, top_n_axes = 10L, top_n_pairs = 8L, mode = "base_pert")
  p_bub_rel <- plot_communication_bubble(res, top_n_axes = 10L, top_n_pairs = 8L, mode = "base_pert", size_by = "relative")
  p_bub_ch <- plot_communication_bubble(res, top_n_axes = 10L, top_n_pairs = 8L, mode = "change")
  expect_s3_class(p_bub_bp, "ggplot")
  expect_s3_class(p_bub_rel, "ggplot")
  expect_s3_class(p_bub_ch, "ggplot")

  # Export all four outputs to disk
  out_dir <- tempfile("sparwalk_export_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  exported <- export_sparwalk_outputs(res, out_dir = out_dir, top_n_axes = 10L, top_n_pairs = 8L, dpi = 150)
  expect_true(file.exists(exported$spatial_table))
  expect_true(file.exists(exported$lr_ranking_table))
  expect_true(file.exists(exported$celltype_ranking_table))
  expect_true(file.exists(exported$celltype_matrix_table))
  expect_true(file.exists(exported$spatial_figure[["png"]]))
  expect_true(file.exists(exported$lr_ranking_figure[["png"]]))
  expect_true(file.exists(exported$celltype_figure[["png"]]))
  expect_true(file.exists(exported$bubble_figure[["png"]]))
  expect_true(file.exists(exported$rds))
})
