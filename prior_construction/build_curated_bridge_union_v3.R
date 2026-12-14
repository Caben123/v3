#!/usr/bin/env Rscript

`%||%` <- function(x, y) if (is.null(x)) y else x

get_script_dir_bridge_v3 <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    return(normalizePath(dirname(sub("^--file=", "", file_arg[[1]])), winslash = "/", mustWork = TRUE))
  }
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

read_table_bridge_v3 <- function(path) {
  path <- path.expand(path %||% "")
  if (!nzchar(path) || !file.exists(path)) stop("Bridge input does not exist: ", path)
  if (grepl("\\.csv$", path, ignore.case = TRUE)) {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  }
}

normalize_gene_bridge_v3 <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[is.na(x)] <- ""
  x
}

split_units_bridge_v3 <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[[1]])) return(character(0))
  out <- unlist(strsplit(as.character(x[[1]]), "[|,;+/\\s_]+", perl = TRUE), use.names = FALSE)
  out <- normalize_gene_bridge_v3(out)
  unique(out[nzchar(out)])
}

pick_col_bridge_v3 <- function(df, candidates) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit)) hit[[1]] else NULL
}

to_bool_bridge_v3 <- function(x, default = FALSE) {
  y <- tolower(trimws(as.character(x)))
  out <- rep(default, length(y))
  out[y %in% c("true", "t", "1", "yes", "y")] <- TRUE
  out[y %in% c("false", "f", "0", "no", "n")] <- FALSE
  out
}

scale_conf_bridge_v3 <- function(x, base = 0.68) {
  numeric_x <- suppressWarnings(as.numeric(x))
  numeric_x[!is.finite(numeric_x)] <- 0
  maximum <- max(numeric_x, na.rm = TRUE)
  if (!is.finite(maximum) || maximum <= 0) return(rep(base, length(numeric_x)))
  pmin(0.99, pmax(0.05, base * (0.55 + 0.45 * log1p(numeric_x) / log1p(maximum))))
}

curated_signaling_sources_bridge_v3 <- function() {
  c(
    "ACSN", "CA1", "CANCERCELLMAP", "CUI2007", "INNATEDB",
    "KEGG-MEDICUS", "LMPID", "MACROPHAGE", "NETPATH", "NRF2OME",
    "PHOSPHOSITE", "REACTOME", "SIGNALINK3", "SIGNOR", "SPIKE",
    "SPIKE_LC", "TRIP", "WANG"
  )
}

has_curated_signaling_source_bridge_v3 <- function(x) {
  allowed <- curated_signaling_sources_bridge_v3()
  vapply(as.character(x), function(value) {
    tokens <- toupper(trimws(unlist(strsplit(value, "[;,|]", perl = TRUE))))
    any(tokens[nzchar(tokens)] %in% allowed)
  }, logical(1))
}

empty_edge_table_bridge_v3 <- function() {
  data.frame(
    src_gene = character(), dst_gene = character(), src_type = character(),
    dst_type = character(), edge_type = character(), sign = numeric(),
    confidence = numeric(), directed = logical(), source_db = character(),
    support_count = numeric(), axis_family = character(), origin_source = character(),
    stringsAsFactors = FALSE
  )
}

load_source_manifest_bridge_v3 <- function(path) {
  manifest <- read_table_bridge_v3(path)
  required_columns <- c("source", "path", "version", "raw_rows", "standardized_rows", "md5", "build_date")
  missing_columns <- setdiff(required_columns, colnames(manifest))
  if (length(missing_columns)) {
    stop("Bridge source manifest missing columns: ", paste(missing_columns, collapse = ", "))
  }
  required_sources <- c("OmniPath", "DoRothEA", "CollecTRI")
  counts <- table(as.character(manifest$source))
  invalid_sources <- required_sources[!required_sources %in% names(counts) | counts[required_sources] != 1L]
  if (length(invalid_sources)) {
    stop("Bridge required sources missing or duplicated: ", paste(invalid_sources, collapse = ", "))
  }

  selected <- manifest[match(required_sources, manifest$source), , drop = FALSE]
  for (i in seq_len(nrow(selected))) {
    source_name <- as.character(selected$source[[i]])
    source_path <- path.expand(as.character(selected$path[[i]]))
    expected_rows <- suppressWarnings(as.numeric(selected$standardized_rows[[i]]))
    expected_md5 <- tolower(trimws(as.character(selected$md5[[i]])))
    if (!is.finite(expected_rows) || expected_rows <= 0 || !file.exists(source_path)) {
      stop("Bridge required source missing or empty: ", source_name)
    }
    actual_md5 <- tolower(unname(tools::md5sum(source_path)))
    if (is.na(actual_md5) || !identical(actual_md5, expected_md5)) {
      stop("Bridge source MD5 mismatch: ", source_name)
    }
    source_data <- read_table_bridge_v3(source_path)
    if (nrow(source_data) != expected_rows) {
      stop("Bridge source row count mismatch: ", source_name)
    }
  }
  selected
}

load_lr_union_bridge_v3 <- function(script_dir) {
  default_path <- file.path(script_dir, "prior_db", "lr_union_v3.tsv")
  path <- Sys.getenv("ST_MIRANK_LR_DB", unset = default_path)
  lr <- read_table_bridge_v3(path)
  required <- c("ligand_subunits", "receptor_subunits", "source_db", "support_count", "weight")
  missing <- setdiff(required, colnames(lr))
  if (length(missing) || nrow(lr) == 0) {
    stop("LR union is missing required data: ", paste(missing, collapse = ", "))
  }
  list(data = lr, path = normalizePath(path.expand(path), winslash = "/", mustWork = TRUE))
}

tf_set_from_sources_bridge_v3 <- function(dorothea, collectri) {
  extract_tf <- function(df) {
    column <- pick_col_bridge_v3(df, c("source_genesymbol", "source", "tf", "TF"))
    if (is.null(column)) stop("TF-target source lacks a TF/source column")
    normalize_gene_bridge_v3(df[[column]])
  }
  tf_set <- unique(c(extract_tf(dorothea), extract_tf(collectri)))
  tf_set[nzchar(tf_set)]
}

lr_edges_bridge_v3 <- function(lr) {
  rows <- list()
  index <- 1L
  for (i in seq_len(nrow(lr))) {
    ligands <- split_units_bridge_v3(lr$ligand_subunits[[i]])
    receptors <- split_units_bridge_v3(lr$receptor_subunits[[i]])
    family <- if ("pathway_family" %in% colnames(lr)) as.character(lr$pathway_family[[i]]) else "GLOBAL"
    if (is.na(family) || !nzchar(family)) family <- "GLOBAL"
    weight <- suppressWarnings(as.numeric(lr$weight[[i]]))
    if (!is.finite(weight)) weight <- 1
    support <- suppressWarnings(as.numeric(lr$support_count[[i]]))
    if (!is.finite(support)) support <- 1
    for (ligand in ligands) for (receptor in receptors) {
      rows[[index]] <- data.frame(
        src_gene = ligand, dst_gene = receptor, src_type = "ligand", dst_type = "receptor",
        edge_type = "ligand_receptor", sign = 1, confidence = pmin(0.99, pmax(0.05, weight)),
        directed = TRUE, source_db = as.character(lr$source_db[[i]]), support_count = support,
        axis_family = family, origin_source = "LR_union", stringsAsFactors = FALSE
      )
      index <- index + 1L
    }
  }
  if (length(rows)) do.call(rbind, rows) else empty_edge_table_bridge_v3()
}

standardize_tf_target_bridge_v3 <- function(df, source_label) {
  source_column <- pick_col_bridge_v3(df, c("source_genesymbol", "source", "tf", "TF"))
  target_column <- pick_col_bridge_v3(df, c("target_genesymbol", "target", "target_gene"))
  if (is.null(source_column) || is.null(target_column)) {
    stop(source_label, " lacks TF-target columns")
  }
  mor_column <- pick_col_bridge_v3(df, c("mor", "sign", "regulation_sign"))
  confidence_column <- pick_col_bridge_v3(df, c("dorothea_level", "confidence", "score", "weight"))
  sign_value <- if (is.null(mor_column)) rep(1, nrow(df)) else sign(suppressWarnings(as.numeric(df[[mor_column]])))
  sign_value[!is.finite(sign_value) | sign_value == 0] <- 1
  if (is.null(confidence_column)) {
    confidence <- rep(0.7, nrow(df))
  } else {
    raw_confidence <- df[[confidence_column]]
    if (is.character(raw_confidence) && any(toupper(raw_confidence) %in% LETTERS[1:5])) {
      level_map <- c(A = 0.95, B = 0.85, C = 0.75, D = 0.65, E = 0.55)
      confidence <- unname(level_map[toupper(raw_confidence)])
    } else {
      confidence <- suppressWarnings(as.numeric(raw_confidence))
    }
    confidence[!is.finite(confidence)] <- 0.7
  }
  out <- data.frame(
    src_gene = normalize_gene_bridge_v3(df[[source_column]]),
    dst_gene = normalize_gene_bridge_v3(df[[target_column]]),
    src_type = "tf", dst_type = "target", edge_type = "tf_target",
    sign = sign_value, confidence = pmin(0.99, pmax(0.05, abs(confidence))),
    directed = TRUE, source_db = source_label, support_count = 1,
    axis_family = "GLOBAL", origin_source = source_label, stringsAsFactors = FALSE
  )
  invalid <- !nzchar(out$src_gene) | !nzchar(out$dst_gene)
  self_loop <- out$src_gene == out$dst_gene & !invalid
  low_confidence <- rep(FALSE, nrow(df))
  if (identical(source_label, "DoRothEA") && !is.null(confidence_column) &&
      identical(confidence_column, "dorothea_level")) {
    levels <- toupper(trimws(as.character(df[[confidence_column]])))
    low_confidence <- !levels %in% c("A", "B", "C")
    low_confidence[is.na(low_confidence)] <- TRUE
  }
  list(
    edges = out[!invalid & !self_loop & !low_confidence, , drop = FALSE],
    removed_undirected = 0L,
    removed_non_curated = 0L,
    removed_low_confidence = sum(low_confidence & !invalid & !self_loop),
    removed_role_invalid = sum(invalid),
    removed_self_loop = sum(self_loop)
  )
}

standardize_omnipath_signal_bridge_v3 <- function(df, receptor_set, tf_set) {
  source_column <- pick_col_bridge_v3(df, c("source_genesymbol", "source", "source_gene"))
  target_column <- pick_col_bridge_v3(df, c("target_genesymbol", "target", "target_gene"))
  if (is.null(source_column) || is.null(target_column)) stop("OmniPath lacks source/target columns")
  direction_column <- pick_col_bridge_v3(df, c("consensus_direction", "is_directed", "directed"))
  stimulation_column <- pick_col_bridge_v3(df, c("consensus_stimulation", "is_stimulation", "stimulation"))
  inhibition_column <- pick_col_bridge_v3(df, c("consensus_inhibition", "is_inhibition", "inhibition"))
  source_db_column <- pick_col_bridge_v3(df, c("sources", "source_db"))
  confidence_column <- pick_col_bridge_v3(df, c("curation_effort", "references_n", "support_count", "confidence"))

  src <- normalize_gene_bridge_v3(df[[source_column]])
  dst <- normalize_gene_bridge_v3(df[[target_column]])
  directed <- if (is.null(direction_column)) rep(FALSE, nrow(df)) else to_bool_bridge_v3(df[[direction_column]])
  stimulation <- if (is.null(stimulation_column)) rep(FALSE, nrow(df)) else to_bool_bridge_v3(df[[stimulation_column]])
  inhibition <- if (is.null(inhibition_column)) rep(FALSE, nrow(df)) else to_bool_bridge_v3(df[[inhibition_column]])
  signs <- ifelse(inhibition & !stimulation, -1, 1)
  confidence <- scale_conf_bridge_v3(
    if (is.null(confidence_column)) rep(1, nrow(df)) else df[[confidence_column]]
  )
  source_db <- if (is.null(source_db_column)) rep("OmniPath", nrow(df)) else as.character(df[[source_db_column]])
  curated_source <- has_curated_signaling_source_bridge_v3(source_db)

  rows <- vector("list", nrow(df))
  invalid <- logical(nrow(df))
  self_loop <- logical(nrow(df))
  for (i in seq_len(nrow(df))) {
    if (!directed[[i]]) next
    if (!curated_source[[i]]) next
    if (!nzchar(src[[i]]) || !nzchar(dst[[i]])) {
      invalid[[i]] <- TRUE
      next
    }
    if (src[[i]] == dst[[i]]) {
      self_loop[[i]] <- TRUE
      next
    }
    src_type <- if (src[[i]] %in% receptor_set) "receptor" else if (src[[i]] %in% tf_set) "tf" else "signaling"
    dst_type <- if (dst[[i]] %in% tf_set) "tf" else if (dst[[i]] %in% receptor_set) "receptor" else "signaling"
    edge_type <- ""
    if (src_type == "receptor" && dst_type == "tf") edge_type <- "receptor_tf"
    if (src_type == "receptor" && dst_type == "signaling") edge_type <- "receptor_signaling"
    if (src_type == "signaling" && dst_type %in% c("signaling", "tf")) edge_type <- "signaling_signaling"
    if (src_type == "tf" && dst_type == "signaling") {
      edge_type <- "tf_target"
      dst_type <- "target"
    }
    if (!nzchar(edge_type)) {
      invalid[[i]] <- TRUE
      next
    }
    rows[[i]] <- data.frame(
      src_gene = src[[i]], dst_gene = dst[[i]], src_type = src_type, dst_type = dst_type,
      edge_type = edge_type, sign = signs[[i]], confidence = round(confidence[[i]], 4),
      directed = TRUE, source_db = source_db[[i]], support_count = 1,
      axis_family = "GLOBAL", origin_source = "OmniPath", stringsAsFactors = FALSE
    )
  }
  kept <- rows[!vapply(rows, is.null, logical(1))]
  list(
    edges = if (length(kept)) do.call(rbind, kept) else empty_edge_table_bridge_v3(),
    removed_undirected = sum(!directed),
    removed_non_curated = sum(directed & !curated_source),
    removed_low_confidence = 0L,
    removed_role_invalid = sum(invalid),
    removed_self_loop = sum(self_loop)
  )
}

deduplicate_edges_bridge_v3 <- function(edges) {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Package data.table is required to build the Bridge union")
  collapse_values <- function(x) {
    values <- trimws(unlist(strsplit(paste(x, collapse = ";"), "[;,|]", perl = TRUE)))
    paste(sort(unique(values[nzchar(values)])), collapse = ";")
  }
  dt <- data.table::as.data.table(edges)
  group_columns <- c("src_gene", "dst_gene", "src_type", "dst_type", "edge_type")
  dt[, sign_count := data.table::uniqueN(sign[sign %in% c(-1, 1)]), by = group_columns]
  conflict_table <- dt[sign_count != 1L, .(
    signs = paste(sort(unique(sign[sign %in% c(-1, 1)])), collapse = ";"),
    source_db = collapse_values(source_db),
    origin_source = collapse_values(origin_source)
  ), by = group_columns]
  kept <- dt[sign_count == 1L, .(
    sign = unique(sign[sign %in% c(-1, 1)])[[1]],
    confidence = round(max(confidence, na.rm = TRUE), 4),
    directed = TRUE,
    source_db = collapse_values(source_db),
    support_count = sum(suppressWarnings(as.numeric(support_count)), na.rm = TRUE),
    axis_family = collapse_values(axis_family),
    origin_source = collapse_values(origin_source)
  ), by = group_columns]
  if (!nrow(conflict_table)) conflict_table <- data.frame(
    src_gene = character(), dst_gene = character(), src_type = character(), dst_type = character(),
    edge_type = character(), signs = character(), source_db = character(), origin_source = character(),
    stringsAsFactors = FALSE
  )
  list(edges = as.data.frame(kept), conflicts = as.data.frame(conflict_table))
}

derive_nodes_bridge_v3 <- function(edges) {
  collapse_sources <- function(x) {
    values <- trimws(unlist(strsplit(paste(x, collapse = ";"), "[;,|]", perl = TRUE)))
    paste(sort(unique(values[nzchar(values)])), collapse = ";")
  }
  node_rows <- data.table::rbindlist(list(
    data.table::data.table(gene_symbol = edges$src_gene, node_type = edges$src_type, source_db = edges$source_db),
    data.table::data.table(gene_symbol = edges$dst_gene, node_type = edges$dst_type, source_db = edges$source_db)
  ))
  nodes <- as.data.frame(node_rows[, .(source_db = collapse_sources(source_db)), by = .(gene_symbol, node_type)])
  nodes$allow_as_seed <- nodes$node_type %in% c("ligand", "receptor", "tf")
  nodes$allow_as_receiver_bridge <- nodes$node_type %in% c("receptor", "signaling", "tf")
  nodes$axis_family <- "GLOBAL"
  nodes[order(nodes$node_type, nodes$gene_symbol), , drop = FALSE]
}

make_bridge_audit_v3 <- function(source_manifest, lr_info, chunks, conflicts, edges, nodes) {
  source_names <- c("LR_union", "OmniPath", "DoRothEA", "CollecTRI", "FINAL_UNION")
  source_rows <- source_manifest[match(c("OmniPath", "DoRothEA", "CollecTRI"), source_manifest$source), , drop = FALSE]
  source_meta <- rbind(
    data.frame(source = "LR_union", version = "curated_union_v3", path = lr_info$path,
               md5 = unname(tools::md5sum(lr_info$path)), required = TRUE,
               raw_rows = nrow(lr_info$data), stringsAsFactors = FALSE),
    data.frame(source = source_rows$source, version = source_rows$version, path = source_rows$path,
               md5 = source_rows$md5, required = TRUE, raw_rows = source_rows$raw_rows,
               stringsAsFactors = FALSE),
    data.frame(source = "FINAL_UNION", version = "v3", path = "", md5 = "", required = FALSE,
               raw_rows = nrow(edges), stringsAsFactors = FALSE)
  )
  standardized <- c(
    nrow(chunks$LR_union$edges), nrow(chunks$OmniPath$edges),
    nrow(chunks$DoRothEA$edges), nrow(chunks$CollecTRI$edges), nrow(edges)
  )
  metric <- function(name) c(
    chunks$LR_union[[name]], chunks$OmniPath[[name]], chunks$DoRothEA[[name]],
    chunks$CollecTRI[[name]], 0L
  )
  conflict_sources <- unlist(strsplit(paste(conflicts$origin_source, collapse = ";"), ";", fixed = TRUE))
  removed_conflict <- vapply(source_names, function(source) sum(conflict_sources == source), integer(1))
  deduplicated <- vapply(source_names, function(source) {
    if (source == "FINAL_UNION") return(nrow(edges))
    sum(grepl(paste0("(^|;)", source, "($|;)"), edges$origin_source))
  }, integer(1))
  final_edges <- deduplicated
  audit <- source_meta
  audit$standardized_rows <- standardized
  audit$removed_undirected <- metric("removed_undirected")
  audit$removed_non_curated <- metric("removed_non_curated")
  audit$removed_low_confidence <- metric("removed_low_confidence")
  audit$removed_role_invalid <- metric("removed_role_invalid")
  audit$removed_self_loop <- metric("removed_self_loop")
  audit$removed_sign_conflict <- removed_conflict
  audit$deduplicated_rows <- deduplicated
  audit$final_edges <- final_edges
  audit$build_date <- rep(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nrow(audit))
  audit$final_nodes <- c(rep(NA_integer_, nrow(audit) - 1L), nrow(nodes))
  audit$selection_policy <- c(
    "curated LR union",
    "directed edge with curated signaling provenance",
    "curated TF-target; DoRothEA confidence A-C",
    "curated CollecTRI TF-target",
    "strict default union; NicheNet ligand-target excluded"
  )
  audit$nichenet_ligand_target_included <- FALSE
  audit
}

publish_bridge_outputs_v3 <- function(staging_dir, out_dir, formal_dir) {
  output_names <- sort(list.files(staging_dir))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  formal <- identical(normalizePath(out_dir, winslash = "/", mustWork = TRUE), formal_dir)
  if (!formal) {
    existing <- list.files(out_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE)
    if (length(existing) && any(unlink(existing, recursive = TRUE, force = TRUE) != 0L)) {
      stop("Failed to clear Bridge output directory")
    }
  }
  for (name in output_names) {
    destination <- file.path(out_dir, name)
    temporary <- paste0(destination, ".new")
    if (file.exists(temporary)) unlink(temporary, force = TRUE)
    if (!file.copy(file.path(staging_dir, name), temporary, overwrite = TRUE)) {
      stop("Failed to stage Bridge output: ", name)
    }
    if (file.exists(destination) && unlink(destination, force = TRUE) != 0L) {
      stop("Failed to replace Bridge output: ", name)
    }
    if (!file.rename(temporary, destination)) stop("Failed to publish Bridge output: ", name)
  }
}

build_curated_bridge_union_v3 <- function(
    script_dir = get_script_dir_bridge_v3(),
    out_dir = file.path(script_dir, "prior_db"),
    source_manifest = file.path(script_dir, "prior_db", "sources", "bridge_source_manifest.csv")) {
  script_dir <- normalizePath(script_dir, winslash = "/", mustWork = TRUE)
  source_manifest <- normalizePath(path.expand(source_manifest), winslash = "/", mustWork = TRUE)
  sources <- load_source_manifest_bridge_v3(source_manifest)
  source_tables <- setNames(lapply(sources$path, read_table_bridge_v3), sources$source)
  lr_info <- load_lr_union_bridge_v3(script_dir)
  lr <- lr_info$data
  receptor_set <- unique(unlist(lapply(lr$receptor_subunits, split_units_bridge_v3), use.names = FALSE))
  tf_set <- tf_set_from_sources_bridge_v3(source_tables$DoRothEA, source_tables$CollecTRI)

  omni <- standardize_omnipath_signal_bridge_v3(source_tables$OmniPath, receptor_set, tf_set)
  dorothea <- standardize_tf_target_bridge_v3(source_tables$DoRothEA, "DoRothEA")
  collectri <- standardize_tf_target_bridge_v3(source_tables$CollecTRI, "CollecTRI")
  lr_chunk <- list(
    edges = lr_edges_bridge_v3(lr), removed_undirected = 0L,
    removed_non_curated = 0L, removed_low_confidence = 0L,
    removed_role_invalid = 0L, removed_self_loop = 0L
  )
  chunks <- list(LR_union = lr_chunk, OmniPath = omni, DoRothEA = dorothea, CollecTRI = collectri)
  combined <- do.call(rbind, lapply(chunks, `[[`, "edges"))
  deduplicated <- deduplicate_edges_bridge_v3(combined)
  edges_internal <- deduplicated$edges
  conflicts <- deduplicated$conflicts
  edges <- edges_internal
  colnames(edges)[colnames(edges) == "origin_source"] <- "source_group"
  nodes <- derive_nodes_bridge_v3(edges)
  audit <- make_bridge_audit_v3(sources, lr_info, chunks, conflicts, edges_internal, nodes)
  manifest <- audit

  out_dir <- path.expand(out_dir)
  dir.create(dirname(out_dir), recursive = TRUE, showWarnings = FALSE)
  staging_dir <- tempfile(paste0(".", basename(out_dir), "_bridge_"), tmpdir = dirname(out_dir))
  dir.create(staging_dir)
  on.exit(unlink(staging_dir, recursive = TRUE, force = TRUE), add = TRUE)
  write.table(edges, file.path(staging_dir, "bridge_union_v3_edges.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(nodes, file.path(staging_dir, "bridge_union_v3_nodes.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(conflicts[, setdiff(colnames(conflicts), "origin_source"), drop = FALSE],
              file.path(staging_dir, "bridge_union_v3_conflicts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.csv(manifest, file.path(staging_dir, "bridge_union_v3_manifest.csv"), row.names = FALSE)
  write.csv(audit, file.path(staging_dir, "bridge_union_v3_source_audit.csv"), row.names = FALSE)

  formal_dir <- normalizePath(file.path(script_dir, "prior_db"), winslash = "/", mustWork = TRUE)
  publish_bridge_outputs_v3(staging_dir, out_dir, formal_dir)
  invisible(list(
    edges = edges, nodes = nodes, manifest = manifest,
    conflicts_path = file.path(out_dir, "bridge_union_v3_conflicts.tsv"),
    edges_path = file.path(out_dir, "bridge_union_v3_edges.tsv"),
    nodes_path = file.path(out_dir, "bridge_union_v3_nodes.tsv")
  ))
}

parse_bridge_build_args_v3 <- function(args) {
  out <- list(out_dir = "", source_manifest = "")
  for (arg in args) {
    if (!grepl("^--[^=]+=", arg)) stop("Arguments must use --name=value syntax: ", arg)
    key <- sub("^--([^=]+)=.*$", "\\1", arg)
    value <- sub("^--[^=]+=", "", arg)
    if (!key %in% names(out)) stop("Unknown argument: --", key)
    out[[key]] <- value
  }
  out
}

if (sys.nframe() == 0L) {
  parsed <- parse_bridge_build_args_v3(commandArgs(trailingOnly = TRUE))
  script_dir <- get_script_dir_bridge_v3()
  build_curated_bridge_union_v3(
    script_dir = script_dir,
    out_dir = if (nzchar(parsed$out_dir)) parsed$out_dir else file.path(script_dir, "prior_db"),
    source_manifest = if (nzchar(parsed$source_manifest)) parsed$source_manifest else
      file.path(script_dir, "prior_db", "sources", "bridge_source_manifest.csv")
  )
}
