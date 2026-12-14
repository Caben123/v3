#!/usr/bin/env Rscript

validate_bridge_source_manifest_v3 <- function(x) {
  required_columns <- c(
    "source", "path", "version", "raw_rows", "standardized_rows", "md5", "build_date"
  )
  missing_columns <- setdiff(required_columns, colnames(x))
  if (length(missing_columns) > 0L) {
    stop("Bridge source manifest missing columns: ", paste(missing_columns, collapse = ", "))
  }

  required_sources <- c("OmniPath", "DoRothEA", "CollecTRI")
  source_counts <- table(as.character(x$source))
  invalid_sources <- required_sources[
    !required_sources %in% names(source_counts) |
      source_counts[required_sources] != 1L
  ]
  if (length(invalid_sources) > 0L) {
    stop("Bridge required sources missing or duplicated: ", paste(invalid_sources, collapse = ", "))
  }

  required_rows <- x[match(required_sources, x$source), , drop = FALSE]
  raw_rows <- suppressWarnings(as.numeric(required_rows$raw_rows))
  standardized_rows <- suppressWarnings(as.numeric(required_rows$standardized_rows))
  paths <- trimws(as.character(required_rows$path))
  md5 <- trimws(as.character(required_rows$md5))
  versions <- trimws(as.character(required_rows$version))

  invalid <- !is.finite(raw_rows) | raw_rows <= 0 |
    !is.finite(standardized_rows) | standardized_rows <= 0 |
    is.na(paths) | !nzchar(paths) | !file.exists(path.expand(paths)) |
    is.na(md5) | !grepl("^[0-9A-Fa-f]{32}$", md5) |
    is.na(versions) | !nzchar(versions)
  if (any(invalid)) {
    stop(
      "Bridge required sources missing, empty, or invalid: ",
      paste(required_rows$source[invalid], collapse = ", ")
    )
  }

  for (index in seq_len(nrow(required_rows))) {
    source_name <- as.character(required_rows$source[[index]])
    source_path <- path.expand(paths[[index]])
    actual_md5 <- unname(tools::md5sum(source_path))
    if (is.na(actual_md5) || !identical(tolower(actual_md5), tolower(md5[[index]]))) {
      stop("Bridge source MD5 mismatch: ", source_name)
    }
    actual_rows <- tryCatch(
      nrow(read_bridge_source_tsv_v3(source_path, source_name)),
      error = function(e) stop("Bridge source TSV validation failed for ", source_name, ": ", e$message)
    )
    if (!identical(as.numeric(actual_rows), standardized_rows[[index]])) {
      stop("Bridge source row count mismatch: ", source_name)
    }
    if (!identical(as.numeric(actual_rows), raw_rows[[index]])) {
      stop("Bridge source raw row count mismatch: ", source_name)
    }
  }

  TRUE
}

read_bridge_source_tsv_v3 <- function(path, source_name) {
  expanded_path <- path.expand(path)
  if (!nzchar(path) || !file.exists(expanded_path)) {
    stop(source_name, " source file does not exist: ", path)
  }
  utils::read.delim(
    expanded_path,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

normalize_collectri_table_v3 <- function(x) {
  if (!is.data.frame(x) || nrow(x) == 0L) stop("CollecTRI data must be a non-empty data frame")
  source_column <- c("source_genesymbol", "source")[c("source_genesymbol", "source") %in% colnames(x)][1]
  target_column <- c("target_genesymbol", "target")[c("target_genesymbol", "target") %in% colnames(x)][1]
  if (is.na(source_column) || is.na(target_column)) stop("CollecTRI data lacks source/target columns")

  source <- toupper(trimws(as.character(x[[source_column]])))
  target <- toupper(trimws(as.character(x[[target_column]])))
  source[grepl("JUN|FOS", source)] <- "AP1"
  source[grepl("REL|NFKB", source)] <- "NFKB"

  if ("mor" %in% colnames(x)) {
    mor <- sign(suppressWarnings(as.numeric(x$mor)))
  } else {
    stimulation_column <- c("consensus_stimulation", "is_stimulation")[
      c("consensus_stimulation", "is_stimulation") %in% colnames(x)
    ][1]
    inhibition_column <- c("consensus_inhibition", "is_inhibition")[
      c("consensus_inhibition", "is_inhibition") %in% colnames(x)
    ][1]
    if (is.na(stimulation_column) || is.na(inhibition_column)) {
      stop("CollecTRI data lacks regulation-sign columns")
    }
    as_bool <- function(value) tolower(trimws(as.character(value))) %in% c("true", "t", "1", "yes")
    stimulation <- as_bool(x[[stimulation_column]])
    inhibition <- as_bool(x[[inhibition_column]])
    mor <- ifelse(inhibition & !stimulation, -1, 1)
  }
  mor[!is.finite(mor) | mor == 0] <- 1
  out <- data.frame(source = source, target = target, mor = as.numeric(mor), stringsAsFactors = FALSE)
  out <- out[nzchar(out$source) & nzchar(out$target), , drop = FALSE]
  out <- out[!duplicated(paste(out$source, out$target, out$mor, sep = "||")), , drop = FALSE]
  rownames(out) <- NULL
  out
}

fetch_collectri_official_v3 <- function(
    url = "https://static.omnipathdb.org/resources/interactions_collectri_9606.tsv.gz") {
  temporary <- tempfile("collectri_", fileext = ".tsv.gz")
  on.exit(unlink(temporary, force = TRUE), add = TRUE)
  curl_binary <- Sys.which("curl")
  if (nzchar(curl_binary)) {
    status <- system2(curl_binary, c(
      "--fail", "--location", "--silent", "--show-error",
      "--retry", "5", "--retry-all-errors", "--connect-timeout", "30",
      "--max-time", "600", "--output", shQuote(temporary), shQuote(url)
    ))
  } else {
    previous_timeout <- getOption("timeout")
    options(timeout = max(300, previous_timeout %||% 60))
    on.exit(options(timeout = previous_timeout), add = TRUE)
    status <- utils::download.file(url, temporary, mode = "wb", quiet = TRUE, method = "libcurl")
  }
  if (!identical(status, 0L) || !file.exists(temporary) || file.info(temporary)$size <= 0) {
    stop("Failed to download CollecTRI from the official OmniPath API")
  }
  normalize_collectri_table_v3(read_bridge_source_tsv_v3(temporary, "CollecTRI"))
}

prepare_bridge_sources_v3 <- function(out_dir,
                                      omnipath_path,
                                      dorothea_path = "",
                                      organism = "human",
                                      collectri_data = NULL,
                                      collectri_fetcher = NULL,
                                      publish_hook = NULL) {
  if (!nzchar(out_dir)) stop("out_dir must not be empty")
  if (!nzchar(omnipath_path)) stop("omnipath_path must not be empty")
  if (length(organism) != 1L || is.na(organism)) {
    stop("Only organism = 'human' is supported")
  }
  organism <- tolower(trimws(as.character(organism)))
  if (!identical(organism, "human")) {
    stop("Only organism = 'human' is supported")
  }
  if (!is.null(collectri_data) && !is.null(collectri_fetcher)) {
    stop("Provide only one of collectri_data and collectri_fetcher")
  }
  if (!is.null(publish_hook) && !is.function(publish_hook)) {
    stop("publish_hook must be a function")
  }

  out_dir <- path.expand(out_dir)
  out_parent <- dirname(out_dir)
  dir.create(out_parent, recursive = TRUE, showWarnings = FALSE)
  out_parent <- normalizePath(out_parent, winslash = "/", mustWork = TRUE)
  out_dir <- file.path(out_parent, basename(out_dir))
  if (file.exists(out_dir) && !dir.exists(out_dir)) {
    stop("out_dir exists and is not a directory: ", out_dir)
  }

  omnipath <- read_bridge_source_tsv_v3(omnipath_path, "OmniPath")

  if (nzchar(dorothea_path)) {
    dorothea <- read_bridge_source_tsv_v3(dorothea_path, "DoRothEA")
    dorothea_version <- "local_tsv"
  } else {
    if (!requireNamespace("decoupleR", quietly = TRUE)) {
      stop("Package decoupleR is required when dorothea_path is not provided")
    }
    dorothea <- decoupleR::get_dorothea(
      organism = "human",
      levels = c("A", "B", "C")
    )
    dorothea_version <- as.character(utils::packageVersion("decoupleR"))
  }

  if (!is.null(collectri_data)) {
    collectri_version <- attr(collectri_data, "bridge_source_version", exact = TRUE) %||% "injected_data"
    collectri <- normalize_collectri_table_v3(collectri_data)
  } else if (!is.null(collectri_fetcher)) {
    if (!is.function(collectri_fetcher)) stop("collectri_fetcher must be a function")
    collectri <- collectri_fetcher(organism = "human", split_complexes = FALSE)
    collectri_version <- "injected_fetcher"
  } else {
    collectri <- fetch_collectri_official_v3()
    collectri_version <- "OmniPath_CollecTRI_static_2023-09-17"
  }
  if (!is.data.frame(collectri)) stop("CollecTRI data must be a data frame")

  staging_dir <- tempfile(
    pattern = paste0(".", basename(out_dir), "_staging_"),
    tmpdir = out_parent
  )
  if (!dir.create(staging_dir, showWarnings = FALSE)) {
    stop("Failed to create staging directory: ", staging_dir)
  }
  backup_active <- FALSE
  published_active <- FALSE
  publish_complete <- FALSE
  had_existing_output <- dir.exists(out_dir)

  backup_dir <- tempfile(
    pattern = paste0(".", basename(out_dir), "_backup_"),
    tmpdir = out_parent
  )
  hook_paths <- function() {
    list(
      out_dir = out_dir,
      staging_dir = staging_dir,
      backup_dir = backup_dir,
      collectri_path = file.path(out_dir, "collectri_human.tsv"),
      dorothea_path = file.path(out_dir, "dorothea_human.tsv"),
      manifest_path = file.path(out_dir, "bridge_source_manifest.csv")
    )
  }
  run_publish_hook <- function(stage) {
    if (is.null(publish_hook)) return(invisible(NULL))
    publish_hook(stage, hook_paths())
  }

  on.exit({
    fatal_message <- NULL
    backup_exists <- file.exists(backup_dir)
    output_exists <- file.exists(out_dir)
    published_files_exist <- all(file.exists(c(
      file.path(out_dir, "dorothea_human.tsv"),
      file.path(out_dir, "collectri_human.tsv"),
      file.path(out_dir, "bridge_source_manifest.csv")
    )))

    if (!publish_complete && backup_exists) {
      output_is_failed_publish <- output_exists &&
        (published_active || (!file.exists(staging_dir) && published_files_exist))
      if (output_is_failed_publish) {
        remove_status <- unlink(out_dir, recursive = TRUE, force = TRUE)
        if (remove_status != 0L || file.exists(out_dir)) {
          fatal_message <- paste0("could not remove failed published output; backup retained at ", backup_dir)
        } else {
          published_active <- FALSE
        }
      }
      if (is.null(fatal_message)) {
        if (file.exists(out_dir)) {
          fatal_message <- paste0("output path is occupied; backup retained at ", backup_dir)
        } else {
          restored <- file.rename(backup_dir, out_dir)
          if (!isTRUE(restored)) {
            fatal_message <- paste0("could not restore previous output; backup retained at ", backup_dir)
          } else {
            backup_active <- FALSE
          }
        }
      }
    } else if (!publish_complete && !had_existing_output && output_exists &&
               (published_active || (!file.exists(staging_dir) && published_files_exist))) {
      remove_status <- unlink(out_dir, recursive = TRUE, force = TRUE)
      if (remove_status != 0L || file.exists(out_dir)) {
        fatal_message <- paste0("could not remove failed new output at ", out_dir)
      }
    }

    if (file.exists(staging_dir)) {
      staging_status <- unlink(staging_dir, recursive = TRUE, force = TRUE)
      if ((staging_status != 0L || file.exists(staging_dir)) && is.null(fatal_message)) {
        fatal_message <- paste0("could not clean staging directory at ", staging_dir)
      }
    }
    if (!is.null(fatal_message)) stop("FATAL: ", fatal_message, call. = FALSE)
  }, add = TRUE)

  dorothea_out <- file.path(staging_dir, "dorothea_human.tsv")
  collectri_out <- file.path(staging_dir, "collectri_human.tsv")
  utils::write.table(
    dorothea,
    dorothea_out,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  utils::write.table(
    collectri,
    collectri_out,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  source_paths <- c(
    normalizePath(path.expand(omnipath_path), winslash = "/", mustWork = TRUE),
    normalizePath(dorothea_out, winslash = "/", mustWork = TRUE),
    normalizePath(collectri_out, winslash = "/", mustWork = TRUE)
  )
  manifest <- data.frame(
    source = c("OmniPath", "DoRothEA", "CollecTRI"),
    path = source_paths,
    version = c("local_snapshot", dorothea_version, collectri_version),
    raw_rows = c(nrow(omnipath), nrow(dorothea), nrow(collectri)),
    standardized_rows = c(nrow(omnipath), nrow(dorothea), nrow(collectri)),
    md5 = unname(tools::md5sum(source_paths)),
    build_date = rep(format(Sys.Date(), "%Y-%m-%d"), 3L),
    stringsAsFactors = FALSE
  )

  validate_bridge_source_manifest_v3(manifest)
  final_manifest <- manifest
  final_manifest$path[final_manifest$source == "DoRothEA"] <-
    file.path(out_dir, "dorothea_human.tsv")
  final_manifest$path[final_manifest$source == "CollecTRI"] <-
    file.path(out_dir, "collectri_human.tsv")
  utils::write.csv(
    final_manifest,
    file.path(staging_dir, "bridge_source_manifest.csv"),
    row.names = FALSE
  )

  if (had_existing_output && !file.rename(out_dir, backup_dir)) {
    stop("Failed to move existing output before publication")
  }
  backup_active <- had_existing_output
  run_publish_hook("after_backup")

  published <- file.rename(staging_dir, out_dir)
  if (!published) {
    stop("Failed to publish staged Bridge sources")
  }
  published_active <- TRUE
  run_publish_hook("after_publish")

  validate_bridge_source_manifest_v3(final_manifest)
  publish_complete <- TRUE

  if (backup_active) {
    cleanup_hook_result <- run_publish_hook("before_backup_cleanup")
    if (identical(cleanup_hook_result, FALSE)) {
      warning(
        "Published Bridge sources are valid, but backup cleanup failed; backup retained at ",
        backup_dir,
        call. = FALSE
      )
      return(final_manifest)
    }
    backup_status <- unlink(backup_dir, recursive = TRUE, force = TRUE)
    if (backup_status != 0L || file.exists(backup_dir)) {
      warning(
        "Published Bridge sources are valid, but backup cleanup failed; backup retained at ",
        backup_dir,
        call. = FALSE
      )
      return(final_manifest)
    }
    backup_active <- FALSE
  }
  final_manifest
}

parse_bridge_source_args_v3 <- function(args) {
  parsed <- list(out_dir = "", omnipath = "", dorothea = "")
  seen <- character(0)
  index <- 1L
  while (index <= length(args)) {
    arg <- args[[index]]
    if (grepl("^--[^=]+=", arg)) {
      key <- sub("^--([^=]+)=.*$", "\\1", arg)
      value <- sub("^--[^=]+=", "", arg)
    } else if (grepl("^--", arg) && index < length(args)) {
      key <- sub("^--", "", arg)
      if (grepl("^--", args[[index + 1L]])) {
        stop("Missing value for command-line argument: --", key)
      }
      index <- index + 1L
      value <- args[[index]]
    } else {
      stop("Invalid command-line argument: ", arg)
    }
    if (!key %in% names(parsed)) stop("Unknown command-line argument: --", key)
    if (key %in% seen) stop("Duplicate command-line argument: --", key)
    seen <- c(seen, key)
    parsed[[key]] <- value
    index <- index + 1L
  }
  parsed
}

main_prepare_bridge_sources_v3 <- function(args = commandArgs(trailingOnly = TRUE)) {
  parsed <- parse_bridge_source_args_v3(args)
  if (!nzchar(parsed$out_dir) || !nzchar(parsed$omnipath)) {
    stop("Required arguments: --out_dir and --omnipath")
  }
  prepare_bridge_sources_v3(
    out_dir = parsed$out_dir,
    omnipath_path = parsed$omnipath,
    dorothea_path = parsed$dorothea
  )
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  main_prepare_bridge_sources_v3()
}
