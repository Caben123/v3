#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(utils)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

split_paths_v3 <- function(x) {
  if (is.null(x) || !length(x)) return(character(0))
  x <- paste(as.character(x), collapse = ",")
  x <- gsub(";", ",", x, fixed = TRUE)
  out <- unlist(strsplit(x, ",", fixed = TRUE), use.names = FALSE)
  out <- trimws(out)
  unique(out[nzchar(out)])
}

to_bool_v3 <- function(x, default = FALSE) {
  if (is.null(x) || !length(x)) return(default)
  x <- tolower(trimws(as.character(x[[1]])))
  if (!nzchar(x)) return(default)
  if (x %in% c("1", "true", "t", "yes", "y")) return(TRUE)
  if (x %in% c("0", "false", "f", "no", "n")) return(FALSE)
  default
}

read_table_auto_v3 <- function(path) {
  p <- path.expand(path)
  if (!file.exists(p)) stop(sprintf("File not found: %s", p))
  if (grepl("\\.csv$", p, ignore.case = TRUE)) {
    read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    read.delim(p, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  }
}

parse_args_v3 <- function(args) {
  out <- list(
    nodes = "",
    edges = "",
    registry = "",
    manifest = "",
    conflicts = "",
    formal = "true",
    out_dir = getwd()
  )
  if (length(args) == 0) return(out)
  for (arg in args) {
    if (!grepl("^--", arg)) next
    kv <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
    key <- kv[[1]]
    val <- if (length(kv) > 1) paste(kv[-1], collapse = "=") else ""
    if (key %in% names(out)) out[[key]] <- val
  }
  out
}

resolve_bridge_jobs_v3 <- function(nodes_paths = character(0),
                                   edges_paths = character(0),
                                   registry_path = "") {
  jobs <- list()

  if (nzchar(registry_path)) {
    reg <- read_table_auto_v3(registry_path)
    req <- c("family", "nodes_file", "edges_file")
    miss <- setdiff(req, colnames(reg))
    if (length(miss) > 0) {
      stop(sprintf("Registry missing required columns: %s", paste(miss, collapse = ", ")))
    }
    if (!"enabled" %in% colnames(reg)) reg$enabled <- TRUE
    reg$enabled <- vapply(reg$enabled, to_bool_v3, logical(1), default = TRUE)
    reg <- reg[reg$enabled %in% TRUE, , drop = FALSE]
    if (nrow(reg) == 0) stop("Registry has no enabled families.")
    reg_dir <- dirname(normalizePath(path.expand(registry_path), winslash = "/", mustWork = TRUE))
    for (i in seq_len(nrow(reg))) {
      fam <- as.character(reg$family[[i]])
      np <- as.character(reg$nodes_file[[i]])
      ep <- as.character(reg$edges_file[[i]])
      if (!nzchar(fam) || !nzchar(np) || !nzchar(ep)) next
      if (!grepl("^(/|[A-Za-z]:|~)", np)) np <- file.path(reg_dir, np)
      if (!grepl("^(/|[A-Za-z]:|~)", ep)) ep <- file.path(reg_dir, ep)
      jobs[[length(jobs) + 1L]] <- list(
        family = fam,
        nodes_file = path.expand(np),
        edges_file = path.expand(ep),
        source = "registry"
      )
    }
  }

  np <- split_paths_v3(nodes_paths)
  ep <- split_paths_v3(edges_paths)
  if (length(np) > 0 || length(ep) > 0) {
    if (length(np) != length(ep)) {
      stop(sprintf("nodes and edges counts differ: nodes=%d edges=%d", length(np), length(ep)))
    }
    for (i in seq_along(np)) {
      nbase <- tools::file_path_sans_ext(basename(np[[i]]))
      ebase <- tools::file_path_sans_ext(basename(ep[[i]]))
      fam_guess <- toupper(gsub("^.*_(vegf|egfr|cxcl12|global|bridge_union).*$", "\\1", paste(nbase, ebase, sep = "_"), ignore.case = TRUE))
      if (fam_guess %in% c("GLOBAL", "BRIDGE_UNION")) fam_guess <- "GLOBAL"
      if (!fam_guess %in% c("VEGF", "EGFR", "CXCL12", "GLOBAL")) fam_guess <- "UNSPECIFIED"
      jobs[[length(jobs) + 1L]] <- list(
        family = fam_guess,
        nodes_file = path.expand(np[[i]]),
        edges_file = path.expand(ep[[i]]),
        source = "explicit"
      )
    }
  }

  if (length(jobs) == 0) stop("No bridge inputs provided. Use --registry or --nodes/--edges.")

  keys <- vapply(jobs, function(x) paste(path.expand(x$nodes_file), path.expand(x$edges_file), sep = "||"), character(1))
  jobs[!duplicated(keys)]
}

validate_nodes_v3 <- function(df, family, nodes_file) {
  rows <- list()
  add_row <- function(item, status, message, value = "") {
    rows[[length(rows) + 1L]] <<- data.frame(
      family = family,
      scope = "nodes",
      item = item,
      status = status,
      message = message,
      value = as.character(value %||% ""),
      nodes_file = nodes_file,
      edges_file = "",
      stringsAsFactors = FALSE
    )
  }

  req <- c("gene_symbol", "node_type", "allow_as_seed", "allow_as_receiver_bridge", "source_db", "axis_family")
  miss <- setdiff(req, colnames(df))
  if (length(miss) > 0) {
    add_row("required_columns", "fail", "missing required node columns", paste(miss, collapse = ";"))
    return(list(rows = rows, pass = FALSE))
  }

  add_row("required_columns", "pass", "all required node columns present")

  gs <- trimws(as.character(df$gene_symbol))
  nt <- tolower(trimws(as.character(df$node_type)))
  fam <- trimws(as.character(df$axis_family))
  src <- trimws(as.character(df$source_db))

  bad_gene <- sum(!nzchar(gs) | is.na(gs))
  add_row("gene_symbol_nonempty", if (bad_gene == 0) "pass" else "fail", "gene_symbol must be non-empty", bad_gene)

  allowed_node_types <- c("ligand", "receptor", "signaling", "tf", "target")
  bad_nt <- sum(!nt %in% allowed_node_types)
  add_row("node_type_allowed", if (bad_nt == 0) "pass" else "fail", "node_type must be ligand/receptor/signaling/tf/target", bad_nt)

  dup_n <- sum(duplicated(paste(gs, nt, sep = "||")))
  add_row("duplicate_nodes", if (dup_n == 0) "pass" else "fail", "duplicate gene_symbol+node_type not allowed", dup_n)

  bad_fam <- sum(!nzchar(fam) | is.na(fam))
  add_row("axis_family_nonempty", if (bad_fam == 0) "pass" else "fail", "axis_family must be non-empty", bad_fam)

  fam_mismatch <- sum(nzchar(family) & toupper(fam) != toupper(family))
  add_row("axis_family_match_job_family", if (fam_mismatch == 0) "pass" else "warn", "axis_family should match family label", fam_mismatch)

  bad_src <- sum(!nzchar(src) | is.na(src))
  add_row("source_db_nonempty", if (bad_src == 0) "pass" else "fail", "source_db must be non-empty", bad_src)

  fail_n <- sum(vapply(rows, function(x) identical(x$status[[1]], "fail"), logical(1)))
  list(rows = rows, pass = fail_n == 0, node_df = data.frame(gene_symbol = gs, node_type = nt, stringsAsFactors = FALSE))
}

validate_edges_v3 <- function(df, family, edges_file, node_df = NULL) {
  rows <- list()
  add_row <- function(item, status, message, value = "") {
    rows[[length(rows) + 1L]] <<- data.frame(
      family = family,
      scope = "edges",
      item = item,
      status = status,
      message = message,
      value = as.character(value %||% ""),
      nodes_file = "",
      edges_file = edges_file,
      stringsAsFactors = FALSE
    )
  }

  req <- c("src_gene", "dst_gene", "src_type", "dst_type", "edge_type", "sign", "confidence", "source_db", "axis_family")
  miss <- setdiff(req, colnames(df))
  if (length(miss) > 0) {
    add_row("required_columns", "fail", "missing required edge columns", paste(miss, collapse = ";"))
    return(list(rows = rows, pass = FALSE))
  }
  add_row("required_columns", "pass", "all required edge columns present")

  sg <- trimws(as.character(df$src_gene))
  dg <- trimws(as.character(df$dst_gene))
  st <- tolower(trimws(as.character(df$src_type)))
  dt <- tolower(trimws(as.character(df$dst_type)))
  et <- tolower(trimws(as.character(df$edge_type)))
  signv <- suppressWarnings(as.numeric(df$sign))
  conf <- suppressWarnings(as.numeric(df$confidence))
  fam <- trimws(as.character(df$axis_family))
  src <- trimws(as.character(df$source_db))
  directed <- if ("directed" %in% colnames(df)) {
    vapply(df$directed, to_bool_v3, logical(1), default = TRUE)
  } else {
    rep(TRUE, nrow(df))
  }

  bad_gene <- sum(!nzchar(sg) | is.na(sg) | !nzchar(dg) | is.na(dg))
  add_row("src_dst_gene_nonempty", if (bad_gene == 0) "pass" else "fail", "src_gene and dst_gene must be non-empty", bad_gene)

  allowed_node_types <- c("ligand", "receptor", "signaling", "tf", "target")
  bad_type <- sum(!st %in% allowed_node_types | !dt %in% allowed_node_types)
  add_row("src_dst_type_allowed", if (bad_type == 0) "pass" else "fail", "src_type/dst_type must be ligand/receptor/signaling/tf/target", bad_type)

  allowed_edge_types <- c("ligand_receptor", "receptor_signaling", "signaling_signaling", "receptor_tf", "tf_target")
  bad_edge_type <- sum(!et %in% allowed_edge_types)
  add_row("edge_type_allowed", if (bad_edge_type == 0) "pass" else "fail", "edge_type must be one of the curated global bridge types", bad_edge_type)

  wrong_lr <- sum(et == "ligand_receptor" & !(st == "ligand" & dt == "receptor"))
  wrong_rt <- sum(et == "receptor_tf" & !(st == "receptor" & dt == "tf"))
  wrong_rs <- sum(et == "receptor_signaling" & !(st == "receptor" & dt == "signaling"))
  wrong_ss <- sum(et == "signaling_signaling" & !(st == "signaling" & dt %in% c("signaling", "tf")))
  wrong_tt <- sum(et == "tf_target" & !(st == "tf" & dt == "target"))
  add_row("edge_structure_ligand_receptor", if (wrong_lr == 0) "pass" else "fail", "ligand_receptor must be ligand->receptor", wrong_lr)
  add_row("edge_structure_receptor_tf", if (wrong_rt == 0) "pass" else "fail", "receptor_tf must be receptor->tf", wrong_rt)
  add_row("edge_structure_receptor_signaling", if (wrong_rs == 0) "pass" else "fail", "receptor_signaling must be receptor->signaling", wrong_rs)
  add_row("edge_structure_signaling_signaling", if (wrong_ss == 0) "pass" else "fail", "signaling_signaling must be signaling->signaling/tf", wrong_ss)
  add_row("edge_structure_tf_target", if (wrong_tt == 0) "pass" else "fail", "tf_target must be tf->target", wrong_tt)

  bad_directed <- sum(!directed %in% TRUE)
  add_row("directed_true", if (bad_directed == 0) "pass" else "fail", "main bridge edges must be directed", bad_directed)

  bad_sign <- sum(!is.finite(signv) | !signv %in% c(-1, 1))
  add_row("sign_valid", if (bad_sign == 0) "pass" else "fail", "sign must be numeric and in {-1,1}", bad_sign)

  bad_conf <- sum(!is.finite(conf) | conf < 0 | conf > 1)
  add_row("confidence_range", if (bad_conf == 0) "pass" else "fail", "confidence must be in [0,1]", bad_conf)

  bad_fam <- sum(!nzchar(fam) | is.na(fam))
  add_row("axis_family_nonempty", if (bad_fam == 0) "pass" else "fail", "axis_family must be non-empty", bad_fam)
  fam_mismatch <- sum(nzchar(family) & toupper(fam) != toupper(family))
  add_row("axis_family_match_job_family", if (fam_mismatch == 0) "pass" else "warn", "axis_family should match family label", fam_mismatch)

  bad_src <- sum(!nzchar(src) | is.na(src))
  add_row("source_db_nonempty", if (bad_src == 0) "pass" else "fail", "source_db must be non-empty", bad_src)

  manual_src <- sum(grepl("manual_curated_bridge_seed", src, fixed = TRUE))
  add_row("manual_source_absent", if (manual_src == 0) "pass" else "fail",
          "manual_curated_bridge_seed is forbidden in the formal Bridge", manual_src)

  dup_n <- sum(duplicated(paste(sg, dg, st, dt, et, sep = "||")))
  add_row("duplicate_edges", if (dup_n == 0) "pass" else "warn", "duplicate edges detected", dup_n)

  if (!is.null(node_df) && nrow(node_df) > 0) {
    src_key <- paste(sg, st, sep = "||")
    dst_key <- paste(dg, dt, sep = "||")
    node_key <- paste(node_df$gene_symbol, node_df$node_type, sep = "||")
    miss_src <- sum(!src_key %in% node_key)
    miss_dst <- sum(!dst_key %in% node_key)
    add_row("edge_src_in_nodes", if (miss_src == 0) "pass" else "fail", "every src_gene/src_type must exist in nodes", miss_src)
    add_row("edge_dst_in_nodes", if (miss_dst == 0) "pass" else "fail", "every dst_gene/dst_type must exist in nodes", miss_dst)
  } else {
    add_row("edge_nodes_crosscheck", "warn", "nodes table missing, skip edge-node consistency check")
  }

  fail_n <- sum(vapply(rows, function(x) identical(x$status[[1]], "fail"), logical(1)))
  list(rows = rows, pass = fail_n == 0)
}

validate_formal_bridge_files_v3 <- function(edges_df, manifest_path, conflicts_path, family) {
  rows <- list()
  add_row <- function(item, status, message, value = "") {
    rows[[length(rows) + 1L]] <<- data.frame(
      family = family, scope = "formal", item = item, status = status,
      message = message, value = as.character(value), nodes_file = "", edges_file = "",
      stringsAsFactors = FALSE
    )
  }

  if (!nzchar(manifest_path) || !file.exists(path.expand(manifest_path))) {
    add_row("manifest_exists", "fail", "formal Bridge manifest is required", manifest_path)
  } else {
    manifest <- tryCatch(read_table_auto_v3(manifest_path), error = identity)
    if (inherits(manifest, "error")) {
      add_row("manifest_read", "fail", conditionMessage(manifest))
    } else {
      required_columns <- c(
        "source", "version", "path", "md5", "required", "raw_rows", "standardized_rows",
        "removed_undirected", "removed_non_curated", "removed_low_confidence",
        "removed_role_invalid", "removed_self_loop", "removed_sign_conflict",
        "deduplicated_rows", "final_edges", "build_date", "selection_policy",
        "nichenet_ligand_target_included"
      )
      missing_columns <- setdiff(required_columns, colnames(manifest))
      add_row("manifest_columns", if (length(missing_columns)) "fail" else "pass",
              "formal manifest columns", paste(missing_columns, collapse = ";"))
      if (!length(missing_columns)) {
        required_sources <- c("OmniPath", "DoRothEA", "CollecTRI")
        source_rows <- manifest[match(required_sources, manifest$source), , drop = FALSE]
        missing_sources <- required_sources[is.na(source_rows$source)]
        valid_rows <- suppressWarnings(as.numeric(source_rows$standardized_rows))
        invalid_sources <- required_sources[is.na(source_rows$source) | !is.finite(valid_rows) | valid_rows <= 0]
        add_row("required_sources_nonempty", if (length(invalid_sources)) "fail" else "pass",
                "OmniPath, DoRothEA and CollecTRI must be non-empty",
                paste(unique(c(missing_sources, invalid_sources)), collapse = ";"))
      }
    }
  }

  if (!nzchar(conflicts_path) || !file.exists(path.expand(conflicts_path))) {
    add_row("conflicts_exists", "fail", "formal Bridge conflict table is required", conflicts_path)
  } else {
    conflicts <- tryCatch(read_table_auto_v3(conflicts_path), error = identity)
    if (inherits(conflicts, "error")) {
      add_row("conflicts_read", "fail", conditionMessage(conflicts))
    } else {
      required_conflict_columns <- c("src_gene", "dst_gene", "src_type", "dst_type", "edge_type")
      missing_conflict_columns <- setdiff(required_conflict_columns, colnames(conflicts))
      add_row("conflicts_columns", if (length(missing_conflict_columns)) "fail" else "pass",
              "conflict table columns", paste(missing_conflict_columns, collapse = ";"))
      if (!length(missing_conflict_columns) && nrow(conflicts)) {
        edge_keys <- paste(edges_df$src_gene, edges_df$dst_gene, edges_df$src_type,
                           edges_df$dst_type, edges_df$edge_type, sep = "||")
        conflict_keys <- paste(conflicts$src_gene, conflicts$dst_gene, conflicts$src_type,
                               conflicts$dst_type, conflicts$edge_type, sep = "||")
        overlap <- sum(edge_keys %in% conflict_keys)
        add_row("conflicts_excluded", if (overlap == 0) "pass" else "fail",
                "sign-conflict edges must not appear in the formal Bridge", overlap)
      }
    }
  }
  list(rows = rows, pass = !any(vapply(rows, function(x) x$status[[1]] == "fail", logical(1))))
}

validate_bridge_schema_v3 <- function(nodes_paths = character(0),
                                      edges_paths = character(0),
                                      registry_path = "",
                                      manifest_path = "",
                                      conflicts_path = "",
                                      formal_mode = FALSE,
                                      out_dir = getwd(),
                                      write_report = TRUE) {
  jobs <- resolve_bridge_jobs_v3(nodes_paths = nodes_paths, edges_paths = edges_paths, registry_path = registry_path)
  rows <- list()
  fam_summary <- list()

  for (j in jobs) {
    fam <- as.character(j$family %||% "UNSPECIFIED")
    nf <- path.expand(j$nodes_file)
    ef <- path.expand(j$edges_file)

    entry_rows <- list()
    pass <- TRUE

    if (!file.exists(nf)) {
      entry_rows[[length(entry_rows) + 1L]] <- data.frame(
        family = fam, scope = "nodes", item = "file_exists", status = "fail",
        message = "nodes file does not exist", value = nf, nodes_file = nf, edges_file = ef, stringsAsFactors = FALSE
      )
      pass <- FALSE
      node_res <- list(node_df = data.frame())
    } else {
      ndf <- tryCatch(read_table_auto_v3(nf), error = function(e) e)
      if (inherits(ndf, "error")) {
        entry_rows[[length(entry_rows) + 1L]] <- data.frame(
          family = fam, scope = "nodes", item = "read", status = "fail",
          message = ndf$message, value = "", nodes_file = nf, edges_file = ef, stringsAsFactors = FALSE
        )
        pass <- FALSE
        node_res <- list(node_df = data.frame())
      } else {
        node_res <- validate_nodes_v3(ndf, family = fam, nodes_file = nf)
        entry_rows <- c(entry_rows, node_res$rows)
        pass <- pass && isTRUE(node_res$pass)
      }
    }

    if (!file.exists(ef)) {
      entry_rows[[length(entry_rows) + 1L]] <- data.frame(
        family = fam, scope = "edges", item = "file_exists", status = "fail",
        message = "edges file does not exist", value = ef, nodes_file = nf, edges_file = ef, stringsAsFactors = FALSE
      )
      pass <- FALSE
    } else {
      edf <- tryCatch(read_table_auto_v3(ef), error = function(e) e)
      if (inherits(edf, "error")) {
        entry_rows[[length(entry_rows) + 1L]] <- data.frame(
          family = fam, scope = "edges", item = "read", status = "fail",
          message = edf$message, value = "", nodes_file = nf, edges_file = ef, stringsAsFactors = FALSE
        )
        pass <- FALSE
      } else {
        edge_res <- validate_edges_v3(edf, family = fam, edges_file = ef, node_df = node_res$node_df %||% NULL)
        entry_rows <- c(entry_rows, edge_res$rows)
        pass <- pass && isTRUE(edge_res$pass)
        if (isTRUE(formal_mode)) {
          formal_res <- validate_formal_bridge_files_v3(
            edf, manifest_path = manifest_path, conflicts_path = conflicts_path, family = fam
          )
          entry_rows <- c(entry_rows, formal_res$rows)
          pass <- pass && isTRUE(formal_res$pass)
        }
      }
    }

    fam_summary[[length(fam_summary) + 1L]] <- data.frame(
      family = fam,
      status = if (pass) "pass" else "fail",
      nodes_file = nf,
      edges_file = ef,
      stringsAsFactors = FALSE
    )
    rows <- c(rows, entry_rows)
  }

  report_df <- if (length(rows) > 0) do.call(rbind, rows) else data.frame(
    family = character(0), scope = character(0), item = character(0), status = character(0),
    message = character(0), value = character(0), nodes_file = character(0), edges_file = character(0),
    stringsAsFactors = FALSE
  )
  fam_df <- if (length(fam_summary) > 0) do.call(rbind, fam_summary) else data.frame(
    family = character(0), status = character(0), nodes_file = character(0), edges_file = character(0), stringsAsFactors = FALSE
  )

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  csv_path <- file.path(out_dir, "bridge_schema_validation_report.csv")
  md_path <- file.path(out_dir, "bridge_schema_validation_report.md")

  if (write_report) {
    write.csv(report_df, csv_path, row.names = FALSE)
    pass_n <- sum(fam_df$status == "pass")
    fail_n <- sum(fam_df$status == "fail")
    lines <- c(
      "# Relay Prior Schema Validation Report",
      "",
      sprintf("- total_families: %d", nrow(fam_df)),
      sprintf("- pass: %d", pass_n),
      sprintf("- fail: %d", fail_n),
      ""
    )
    if (nrow(fam_df) > 0) {
      lines <- c(lines, "## Family status")
      for (i in seq_len(nrow(fam_df))) {
        lines <- c(lines, sprintf("- %s: %s", fam_df$family[[i]], fam_df$status[[i]]))
      }
      lines <- c(lines, "")
    }
    if (nrow(report_df) > 0) {
      lines <- c(lines, "## Failed checks")
      bad <- report_df[report_df$status == "fail", , drop = FALSE]
      if (nrow(bad) == 0) {
        lines <- c(lines, "- none")
      } else {
        for (i in seq_len(nrow(bad))) {
          lines <- c(lines, sprintf("- [%s] %s/%s: %s (%s)", bad$family[[i]], bad$scope[[i]], bad$item[[i]], bad$message[[i]], bad$value[[i]]))
        }
      }
    }
    writeLines(lines, md_path, useBytes = TRUE)
  }

  list(
    report = report_df,
    family_status = fam_df,
    csv_path = csv_path,
    md_path = md_path,
    pass = nrow(fam_df) > 0 && all(fam_df$status == "pass")
  )
}

if (!interactive() && sys.nframe() == 0) {
  args <- parse_args_v3(commandArgs(trailingOnly = TRUE))
  script_dir <- tryCatch(
    {
      cmd_args <- commandArgs(trailingOnly = FALSE)
      file_arg <- "--file="
      script_path <- sub(file_arg, "", cmd_args[grep(file_arg, cmd_args)])
      if (length(script_path) > 0) dirname(normalizePath(script_path[[1]], winslash = "/", mustWork = TRUE)) else getwd()
    },
    error = function(e) getwd()
  )

  if (nzchar(args$registry)) {
    stop("Registry-based bridge validation is no longer supported. Use --nodes and --edges.")
  }
  nodes_arg <- if (nzchar(args$nodes)) args$nodes else file.path(script_dir, "prior_db", "bridge_union_v3_nodes.tsv")
  edges_arg <- if (nzchar(args$edges)) args$edges else file.path(script_dir, "prior_db", "bridge_union_v3_edges.tsv")
  formal_mode <- to_bool_v3(args$formal, default = TRUE)
  manifest_arg <- if (nzchar(args$manifest)) args$manifest else file.path(script_dir, "prior_db", "bridge_union_v3_manifest.csv")
  conflicts_arg <- if (nzchar(args$conflicts)) args$conflicts else file.path(script_dir, "prior_db", "bridge_union_v3_conflicts.tsv")

  res <- validate_bridge_schema_v3(
    nodes_paths = nodes_arg,
    edges_paths = edges_arg,
    registry_path = "",
    manifest_path = manifest_arg,
    conflicts_path = conflicts_arg,
    formal_mode = formal_mode,
    out_dir = args$out_dir %||% getwd(),
    write_report = TRUE
  )

  cat(sprintf("relay-prior schema validation report written: %s\n", normalizePath(res$csv_path, winslash = "/", mustWork = FALSE)))
  cat(sprintf("relay-prior schema validation markdown written: %s\n", normalizePath(res$md_path, winslash = "/", mustWork = FALSE)))
  if (!isTRUE(res$pass)) quit(save = "no", status = 1)
}
