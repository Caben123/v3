#' @keywords internal
"_PACKAGE"

#' @importFrom dplyr %>%
#' @importFrom rlang .data
#' @importFrom Matrix Matrix sparseMatrix Diagonal nnzero rowSums colSums t
NULL

utils::globalVariables(c(
  "axis_budget_group", "axis_budget_weight", "axis_compute_weight",
  "axis_effect_score", "axis_family", "axis_id", "axis_score_mode",
  "axis_source", "base_signal", "budgeted_base_signal", "budgeted_pert_signal",
  "budgeted_score", "dst_gene", "dst_type", "edge_type", "gene", "gene_symbol",
  "importance", "ligand", "ligand_fc_max_abs_log", "ligand_subunits",
  "node_type", "path_length", "path_nodes", "pert_signal", "raw_base_signal",
  "raw_pert_signal", "raw_score", "receiver_cell_type", "receptor",
  "receptor_fc_max_abs_log", "receptor_subunits", "score", "sender_cell_type",
  "sign", "source_db", "spatial_edge_n", "src_gene", "src_type", "target",
  "target_gene", "tf", "weight", "k", "n_spots"
))
