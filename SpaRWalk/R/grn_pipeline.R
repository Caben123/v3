#' Export Per-Cell-Type Expression for GRNBoost2 (Step 1a)
#'
#' Applies the SpaRWalk v4-dev (SCENIC-style) gene filter independently within
#' each cell type and exports Matrix Market matrices (`<tag>_cells_x_genes.mtx`),
#' gene lists (`<tag>_genes.txt`), candidate TF lists (`<tag>_tfs.txt`), and
#' `export_summary.tsv` for Step 1b (`run_grnboost2()`).
#'
#' @param counts Either a `Seurat` object (requiring `SeuratObject`) or a
#'   genes-by-cells raw UMI count matrix (`matrix` or `dgCMatrix`).
#' @param cell_types Character vector of cell-type labels (length `ncol(counts)`)
#'   when `counts` is a matrix, or the metadata column name (length-1 character)
#'   when `counts` is a `Seurat` object.
#' @param prior_grn Path to a prior GRN TSV/CSV file (e.g. `grn_union_v3.tsv`)
#'   or a `data.frame` containing a `tf` column.
#' @param out_dir Output directory where exported files are written.
#' @param min_cells Minimum number of detected cells per gene within a cell type
#'   (default `10L`).
#' @param condition_col Optional metadata column name (only used when `counts`
#'   is a `Seurat` object) to filter pre-treatment cells.
#' @param condition_value Optional value of `condition_col` to keep.
#' @param assay Assay name when `counts` is a `Seurat` object (default `"RNA"`).
#' @param layer Layer name when `counts` is a `Seurat` object (default `"counts"`).
#'
#' @return Invisibly returns the `export_summary` data.frame.
#' @export
export_celltype_expression <- function(counts,
                                       cell_types,
                                       prior_grn,
                                       out_dir,
                                       min_cells = 10L,
                                       condition_col = "",
                                       condition_value = "",
                                       assay = "RNA",
                                       layer = "counts") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  min_cells <- as.integer(min_cells)
  if (!is.finite(min_cells) || min_cells < 1L) {
    stop("min_cells must be a positive integer.")
  }

  if (inherits(counts, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      stop("Package 'SeuratObject' is required when `counts` is a Seurat object.")
    }
    if (!is.character(cell_types) || length(cell_types) != 1L) {
      stop("When `counts` is a Seurat object, `cell_types` must be a metadata column name.")
    }
    if (assay %in% SeuratObject::Assays(counts)) {
      counts[[assay]] <- tryCatch(
        SeuratObject::JoinLayers(counts[[assay]]),
        error = function(e) counts[[assay]]
      )
    }
    C <- SeuratObject::LayerData(counts, assay = assay, layer = layer)
    md <- counts@meta.data
    stopifnot(identical(colnames(C), rownames(md)))
    keep <- rep(TRUE, ncol(C))
    if (nzchar(condition_col)) {
      keep <- as.character(md[[condition_col]]) == as.character(condition_value)
    }
    ct <- as.character(md[[cell_types]])
  } else {
    C <- methods::as(counts, "CsparseMatrix")
    if (length(cell_types) != ncol(C)) {
      stop("Length of `cell_types` must equal `ncol(counts)`.")
    }
    keep <- rep(TRUE, ncol(C))
    ct <- as.character(cell_types)
  }

  if (is.character(prior_grn) && length(prior_grn) == 1L) {
    prior_df <- read_tabular_file_v3(prior_grn)
  } else if (is.data.frame(prior_grn)) {
    prior_df <- prior_grn
  } else {
    stop("`prior_grn` must be a file path or data.frame.")
  }
  tf_col <- pick_first_col_v3(prior_df, c("tf", "TF", "source", "regulator"))
  if (is.null(tf_col)) {
    stop("`prior_grn` must contain a TF column (e.g. 'tf' or 'source').")
  }
  tfs_prior <- unique(toupper(as.character(prior_df[[tf_col]])))

  rownames(C) <- toupper(rownames(C))
  summ <- list()

  for (k in sort(unique(ct[keep]))) {
    idx <- which(keep & ct == k)
    n <- length(idx)
    Ck <- C[, idx, drop = FALSE]
    det <- Matrix::rowSums(Ck > 0)
    tot <- Matrix::rowSums(Ck)
    g_ok <- det >= max(ceiling(0.01 * n), min_cells) & tot >= 3 * 0.01 * n

    E <- Ck %*% Matrix::Diagonal(x = 1e4 / pmax(Matrix::colSums(Ck), 1))
    E@x <- log1p(E@x)
    dimnames(E) <- dimnames(Ck)
    E <- E[g_ok, , drop = FALSE]

    tag <- gsub("[^A-Za-z0-9]+", "_", k)
    genes_here <- as.character(rownames(E))
    Matrix::writeMM(
      methods::as(Matrix::t(E), "CsparseMatrix"),
      file.path(out_dir, paste0(tag, "_cells_x_genes.mtx"))
    )
    writeLines(genes_here, file.path(out_dir, paste0(tag, "_genes.txt")))
    tf_here <- intersect(genes_here, tfs_prior)
    writeLines(tf_here, file.path(out_dir, paste0(tag, "_tfs.txt")))

    summ[[k]] <- data.frame(
      cell_type = k,
      tag = tag,
      n_cells = as.integer(n),
      genes_kept = as.integer(sum(g_ok)),
      tfs_kept = as.integer(length(tf_here)),
      min_detected_cells = as.integer(max(ceiling(0.01 * n), min_cells)),
      min_total_umi = 3 * 0.01 * n,
      stringsAsFactors = FALSE
    )
    utils::write.table(
      do.call(rbind, summ),
      file.path(out_dir, "export_summary.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }

  summary_df <- do.call(rbind, summ)
  rownames(summary_df) <- NULL
  invisible(summary_df)
}

#' Run Bundled Python GRNBoost2 Across Cell Types (Step 1b)
#'
#' Invokes the bundled `inst/python/grnboost2_runs_v4.py` script to compute
#' repeated GRNBoost2 TF-target importance scores averaged across `runs`
#' independent random seeds (default `20L`, `seed = 20261104L`).
#'
#' @param in_dir Input directory created by `export_celltype_expression()`.
#' @param out_dir Output directory for `<tag>_importance.tsv.gz` and
#'   `<tag>_grnboost2_meta.txt`.
#' @param python Path to the Python executable with `arboreto`, `joblib`,
#'   `numpy`, `pandas`, and `scipy` installed (default `"python3"`).
#' @param runs Number of repeated GRNBoost2 fits per cell type (default `20L`).
#' @param n_jobs Number of parallel worker processes (default `8L`).
#' @param seed Base random seed (default `20261104L`).
#' @param cell_types Optional character vector of cell-type tags to run.
#' @param max_targets Optional integer (> 0) for smoke-test target subsampling.
#'
#' @return Invisibly returns `out_dir`.
#' @export
run_grnboost2 <- function(in_dir,
                          out_dir,
                          python = "python3",
                          runs = 20L,
                          n_jobs = 8L,
                          seed = 20261104L,
                          cell_types = character(0),
                          max_targets = 0L) {
  script <- system.file("python", "grnboost2_runs_v4.py", package = "SpaRWalk")
  if (!nzchar(script) || !file.exists(script)) {
    stop("Could not locate bundled Python script 'inst/python/grnboost2_runs_v4.py'.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  args <- c(
    script,
    "--in-dir", normalizePath(in_dir, mustWork = TRUE),
    "--out-dir", normalizePath(out_dir, mustWork = FALSE),
    "--runs", as.character(as.integer(runs)),
    "--n-jobs", as.character(as.integer(n_jobs)),
    "--seed", as.character(as.integer(seed)),
    "--max-targets", as.character(as.integer(max_targets))
  )
  if (length(cell_types) > 0L) {
    args <- c(args, "--cell-types", paste(cell_types, collapse = ","))
  }
  status <- system2(python, args = args)
  if (!identical(as.integer(status), 0L)) {
    stop(sprintf("GRNBoost2 exited with non-zero status %s.", as.character(status)))
  }
  invisible(out_dir)
}

#' Build Cell-Type-Specific Prior-Pruned GRNs from GRNBoost2 Output (Step 1c)
#'
#' Reads `<tag>_importance.tsv.gz` and `<tag>_grnboost2_meta.txt` for each cell
#' type, prunes edges against the prior GRN, and applies target-gene (row)
#' damped normalization (`importance / (rowSum + lambda)`). Cell types with
#' fewer than 2 TFs or zero surviving edges are preserved as valid empty GRNs
#' (`grn_status = "no_grn_*"`) so they do not propagate perturbations while still
#' participating in spatial communication scoring.
#'
#' @param importance_dir Directory containing `<tag>_importance.tsv.gz` files.
#' @param cell_types Character vector of cell-type names.
#' @param prior_grn Prior GRN `data.frame` or path to `grn_union_v3.tsv`.
#' @param row_lambda Row-damping parameter `"auto"` (median target row sum,
#'   default) or a non-negative numeric value.
#'
#' @return Named list of sparse matrices (`dgCMatrix`), one per cell type.
#' @export
build_celltype_grns <- function(importance_dir,
                                cell_types,
                                prior_grn,
                                row_lambda = "auto") {
  if (is.character(prior_grn) && length(prior_grn) == 1L) {
    prior_df <- load_grn_prior_v3(grn_path = prior_grn)
  } else if (is.data.frame(prior_grn)) {
    prior_df <- prior_grn
    if (!all(c("tf", "target_gene") %in% colnames(prior_df))) {
      tf_col <- pick_first_col_v3(prior_df, c("tf", "TF", "source", "regulator"))
      tg_col <- pick_first_col_v3(prior_df, c("target_gene", "target", "gene"))
      if (is.null(tf_col) || is.null(tg_col)) {
        stop("`prior_grn` must contain TF and target columns.")
      }
      prior_df <- data.frame(
        tf = toupper(as.character(prior_df[[tf_col]])),
        target_gene = toupper(as.character(prior_df[[tg_col]])),
        stringsAsFactors = FALSE
      )
    }
  } else {
    stop("`prior_grn` must be a file path or data.frame.")
  }

  grn_list <- stats::setNames(vector("list", length(cell_types)), cell_types)
  for (ct in cell_types) {
    tag <- gsub("[^A-Za-z0-9]+", "_", ct)
    imp_file <- file.path(importance_dir, paste0(tag, "_importance.tsv.gz"))
    if (!file.exists(imp_file)) {
      imp_file_plain <- file.path(importance_dir, paste0(tag, "_importance.tsv"))
      if (file.exists(imp_file_plain)) {
        imp_file <- imp_file_plain
      } else {
        stop(sprintf("Missing GRNBoost2 importance file for cell type '%s': %s", ct, imp_file))
      }
    }
    meta_file <- file.path(importance_dir, paste0(tag, "_grnboost2_meta.txt"))
    meta_status <- read_grnboost2_status_v4(meta_file)
    imp_df <- utils::read.delim(imp_file, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
    grn_list[[ct]] <- build_grn_from_importance_v4(
      importance_df = imp_df,
      prior_net = prior_df,
      row_lambda = row_lambda,
      cell_type = ct,
      no_grn_reason = meta_status
    )
  }

  if (all(vapply(grn_list, is_no_grn_v4, logical(1)))) {
    stop("None of the requested cell types have a non-empty GRN after prior pruning.")
  }
  grn_list
}
