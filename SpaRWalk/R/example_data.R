#' Generate a Self-Contained Synthetic SpaRWalk Example Dataset
#'
#' Creates a compact hexagonal spatial transcriptomics dataset (120 spots,
#' 4 cell types: `Tumor`, `CAF`, `Macrophage`, `T_cell`, and a curated mini
#' network of ligands, receptors, signaling mediators, and TFs) so users can
#' immediately test `run_sparwalk()`, ranking tables, and all four visualization
#' outputs without external prior files.
#'
#' @param seed Random seed (default `20261213L`).
#'
#' @return A named list with `st_spatial`, `st_expression`, `sc_avg_log`,
#'   `sc_st_decon`, `grn_list`, `lr_database`, `bridge_nodes`, `bridge_edges`,
#'   and `drug_target` (`"NTN1"`).
#' @export
make_sparwalk_example_data <- function(seed = 20261213L) {
  set.seed(as.integer(seed))

  # 10 x 12 hexagonal lattice (120 spots)
  nx <- 12L
  ny <- 10L
  grid_idx <- expand.grid(ix = seq_len(nx), iy = seq_len(ny))
  x <- (grid_idx$ix - 1) + 0.5 * ((grid_idx$iy - 1) %% 2L)
  y <- (grid_idx$iy - 1) * sqrt(3) / 2
  n_spots <- nrow(grid_idx)
  spots <- sprintf("spot_%03d", seq_len(n_spots))
  st_spatial <- cbind(x = x, y = y)
  rownames(st_spatial) <- spots

  # Spatially structured cell-type proportions (tumor core + CAF ring + immune)
  cell_types <- c("Tumor", "CAF", "Macrophage", "T_cell")
  dist_center <- sqrt((x - mean(x))^2 + (y - mean(y))^2)
  raw_prop <- cbind(
    Tumor = exp(-0.35 * dist_center^2) + stats::runif(n_spots, 0.02, 0.12),
    CAF = exp(-0.45 * (dist_center - 3.2)^2) + stats::runif(n_spots, 0.05, 0.18),
    Macrophage = exp(-0.30 * (dist_center - 4.4)^2) + stats::runif(n_spots, 0.04, 0.16),
    T_cell = exp(-0.22 * (dist_center - 5.2)^2) + stats::runif(n_spots, 0.03, 0.15)
  )
  sc_st_decon <- raw_prop / rowSums(raw_prop)
  rownames(sc_st_decon) <- spots
  colnames(sc_st_decon) <- cell_types

  genes <- c(
    "NTN1", "UNC5B", "ADORA2B", "DCC",
    "STAT3", "TP53", "NFKB1", "MYC", "FOSL1",
    "COL1A1", "COL1A2", "FN1", "MIF", "CSF1", "CCL2", "CXCL12", "VEGFA", "TGFB1",
    "CD44", "ITGA5", "ITGB1", "CD74", "CXCR4", "CSF1R", "CCR2", "KDR", "TGFBR2", "SDC1"
  )

  # Cell-type average log1p expression
  base_mat <- matrix(0.45, nrow = length(genes), ncol = length(cell_types), dimnames = list(genes, cell_types))
  base_mat["NTN1", ] <- c(2.2, 0.3, 0.2, 0.1)
  base_mat["UNC5B", ] <- c(0.9, 1.8, 1.1, 0.6)
  base_mat["ADORA2B", ] <- c(0.8, 1.2, 1.5, 0.4)
  base_mat["DCC", ] <- c(0.4, 0.7, 0.3, 0.2)
  base_mat[c("COL1A1", "COL1A2", "FN1"), "CAF"] <- c(3.1, 2.9, 2.5)
  base_mat[c("MIF", "VEGFA", "TGFB1"), "Tumor"] <- c(2.6, 2.1, 1.8)
  base_mat[c("CSF1", "CCL2", "CXCL12"), "CAF"] <- c(1.9, 1.7, 2.2)
  base_mat[c("CSF1R", "CCR2", "CD74"), "Macrophage"] <- c(2.4, 2.0, 2.5)
  base_mat[c("CD44", "ITGA5", "ITGB1", "SDC1"), "Tumor"] <- c(2.3, 1.8, 2.1, 1.9)
  base_mat[c("CXCR4", "CD44", "TGFBR2"), "T_cell"] <- c(2.3, 1.9, 1.7)
  base_mat[c("STAT3", "TP53", "NFKB1", "MYC", "FOSL1"), ] <- 1.4
  sc_avg_log <- base_mat

  # Spot-level observed expression (linear scale) = prop * expm1(sc_avg_log) + noise
  E_lin <- expm1(sc_avg_log)
  st_expression <- sc_st_decon %*% t(E_lin)
  noise <- matrix(stats::rlnorm(length(st_expression), meanlog = 0, sdlog = 0.15), nrow = n_spots)
  st_expression <- st_expression * noise
  rownames(st_expression) <- spots
  colnames(st_expression) <- genes

  # Prior LR database (including a multi-subunit complex)
  lr_database <- data.frame(
    ligand = c("NTN1", "NTN1", "COL1A1", "COL1A2", "FN1", "MIF", "MIF", "CSF1", "CCL2", "CXCL12", "VEGFA", "TGFB1"),
    receptor = c("UNC5B", "ADORA2B", "CD44", "SDC1", "ITGA5_ITGB1", "CD74", "CD44_CD74", "CSF1R", "CCR2", "CXCR4", "KDR", "TGFBR2"),
    weight = c(0.95, 0.85, 0.90, 0.88, 0.92, 0.90, 0.88, 0.91, 0.87, 0.93, 0.86, 0.89),
    stringsAsFactors = FALSE
  )

  # Bridge prior (receptor -> TF and ligand shortcut -> TF)
  bridge_edges <- data.frame(
    src_gene = c("UNC5B", "UNC5B", "ADORA2B", "ADORA2B", "NTN1", "NTN1"),
    dst_gene = c("STAT3", "NFKB1", "STAT3", "FOSL1", "STAT3", "MYC"),
    src_type = c("receptor", "receptor", "receptor", "receptor", "ligand", "ligand"),
    dst_type = rep("tf", 6L),
    edge_type = c("receptor_tf", "receptor_tf", "receptor_tf", "receptor_tf", "signaling_tf", "signaling_tf"),
    weight = c(0.95, 0.82, 0.90, 0.76, 0.85, 0.72),
    stringsAsFactors = FALSE
  )
  bridge_nodes <- data.frame(
    gene_symbol = unique(c(bridge_edges$src_gene, bridge_edges$dst_gene)),
    node_type = c("receptor", "receptor", "ligand", "tf", "tf", "tf", "tf"),
    stringsAsFactors = FALSE
  )

  # Cell-type-specific row-normalized GRNs (rows = targets, cols = TFs)
  make_ct_grn <- function(scale_factor, ct_name) {
    edges <- data.frame(
      tf = c(
        "STAT3", "STAT3", "STAT3", "STAT3", "STAT3",
        "NFKB1", "NFKB1", "NFKB1", "NFKB1",
        "FOSL1", "FOSL1", "FOSL1",
        "MYC", "MYC", "MYC"
      ),
      target = c(
        "COL1A1", "COL1A2", "FN1", "VEGFA", "TGFB1",
        "CSF1", "CCL2", "CXCL12", "CD44",
        "ITGA5", "ITGB1", "SDC1",
        "MIF", "CD74", "CXCR4"
      ),
      importance = c(
        3.2, 2.8, 2.4, 2.1, 1.9,
        2.9, 2.6, 2.2, 1.8,
        2.3, 2.0, 1.7,
        2.5, 2.1, 1.9
      ) * scale_factor,
      stringsAsFactors = FALSE
    )
    prior_net <- data.frame(tf = edges$tf, target_gene = edges$target, stringsAsFactors = FALSE)
    build_grn_from_importance_v4(edges, prior_net = prior_net, row_lambda = "auto", cell_type = ct_name)
  }

  grn_list <- list(
    Tumor = make_ct_grn(1.1, "Tumor"),
    CAF = make_ct_grn(1.4, "CAF"),
    Macrophage = make_ct_grn(0.95, "Macrophage"),
    T_cell = make_ct_grn(0.75, "T_cell")
  )

  list(
    st_spatial = st_spatial,
    st_expression = st_expression,
    sc_avg_log = sc_avg_log,
    sc_st_decon = sc_st_decon,
    grn_list = grn_list,
    lr_database = lr_database,
    bridge_nodes = bridge_nodes,
    bridge_edges = bridge_edges,
    drug_target = "NTN1",
    perturbation_mode = "ligand_neutralization"
  )
}
