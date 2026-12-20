#!/usr/bin/env Rscript
# Build a static EPICv1-EPICv2 probe reference from the Peters et al. 2024 manifest.
#
# Compatible with:
#   - the full public file 12864_2024_10027_MOESM4_ESM.csv
#   - the small excerpt in data/example_manifest.csv
#
# Required columns:
#   IlmnID, Name, EPICv1probeID,
#   Rep_results_by_NAME, Rep_results_by_SEQUENCE, Rep_results_by_LOCATION
#
# In the published file, missing EPICv1probeID values are stored as the string "NA".
# Missing recommendation fields are stored as empty strings.

POSITIVE_CATEGORIES <- c(
  "Best sensitivity",
  "Superior probe",
  "Best precision",
  "Best precision by group mean"
)

SENSITIVITY_SUPERIOR_CATEGORIES <- c("Best sensitivity", "Superior probe")

REP_COLS <- c(
  "Rep_results_by_NAME",
  "Rep_results_by_SEQUENCE",
  "Rep_results_by_LOCATION"
)

REQUIRED_MANIFEST_COLS <- c("IlmnID", "Name", "EPICv1probeID", REP_COLS)

FULL_MANIFEST_NAME <- "12864_2024_10027_MOESM4_ESM.csv"

demo_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1L) {
    return(normalizePath(file.path(dirname(sub("^--file=", "", file_arg)), "..")))
  }
  normalizePath(getwd())
}

is_missing_token <- function(x) {
  is.na(x) | x == "" | toupper(x) == "NA"
}

normalize_blank <- function(x) {
  x[is_missing_token(x)] <- ""
  x
}

default_manifest_path <- function(root = demo_root(), prefer_example = FALSE) {
  full_path <- file.path(root, "data", FULL_MANIFEST_NAME)
  example_path <- file.path(root, "data", "example_manifest.csv")
  if (!prefer_example && file.exists(full_path)) {
    return(full_path)
  }
  if (file.exists(example_path)) {
    return(example_path)
  }
  if (file.exists(full_path)) {
    return(full_path)
  }
  stop(
    "No manifest found. Download the public Peters et al. 2024 file with\n",
    "  Rscript scripts/00_download_manifest.R\n",
    "or place it at data/", FULL_MANIFEST_NAME,
    call. = FALSE
  )
}

read_manifest <- function(path) {
  if (!file.exists(path)) {
    stop("Manifest not found: ", path, call. = FALSE)
  }

  header <- names(utils::read.csv(
    path,
    nrows = 1L,
    stringsAsFactors = FALSE,
    check.names = FALSE
  ))
  missing <- setdiff(REQUIRED_MANIFEST_COLS, header)
  if (length(missing) > 0L) {
    stop("Manifest is missing column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }

  # The published manifest has 80 columns and is about 1.2 GB. Reading only the
  # columns used for probe selection keeps the demo usable on a laptop.
  col_classes <- ifelse(header %in% REQUIRED_MANIFEST_COLS, "character", "NULL")
  manifest <- utils::read.csv(
    path,
    colClasses = col_classes,
    stringsAsFactors = FALSE,
    na.strings = character(),
    check.names = FALSE
  )

  manifest$EPICv1probeID[is_missing_token(manifest$EPICv1probeID)] <- NA_character_
  for (col in REP_COLS) {
    manifest[[col]] <- normalize_blank(manifest[[col]])
  }
  manifest
}

has_complete_recommendations <- function(df) {
  df$Rep_results_by_NAME != "" &
    df$Rep_results_by_SEQUENCE != "" &
    df$Rep_results_by_LOCATION != ""
}

score_replicate <- function(df) {
  scores <- sapply(REP_COLS, function(col) as.integer(df[[col]] %in% POSITIVE_CATEGORIES))
  if (is.null(dim(scores))) {
    scores <- matrix(scores, nrow = 1L)
  }
  as.integer(rowSums(scores))
}

is_unanimous_sensitivity_or_superior <- function(df) {
  as.integer(
    df$Rep_results_by_NAME %in% SENSITIVITY_SUPERIOR_CATEGORIES &
      df$Rep_results_by_SEQUENCE %in% SENSITIVITY_SUPERIOR_CATEGORIES &
      df$Rep_results_by_LOCATION %in% SENSITIVITY_SUPERIOR_CATEGORIES
  )
}

empty_excluded <- function() {
  data.frame(
    EPICv1probeID = character(),
    Name = character(),
    n_replicates = integer(),
    n_with_complete_recommendations = integer(),
    candidate_IlmnIDs = character(),
    metadata_category = character(),
    reason = character(),
    stringsAsFactors = FALSE
  )
}

empty_default_selected <- function() {
  data.frame(
    EPICv1probeID = character(),
    Name = character(),
    selected_IlmnID = character(),
    Rep_results_by_NAME = character(),
    Rep_results_by_SEQUENCE = character(),
    Rep_results_by_LOCATION = character(),
    score = integer(),
    all_match = integer(),
    selection_reason = character(),
    message = character(),
    n_replicates = integer(),
    candidate_IlmnIDs = character(),
    metadata_category = character(),
    reason = character(),
    stringsAsFactors = FALSE
  )
}

build_epic_reference <- function(manifest) {
  epic1 <- manifest[!is.na(manifest$EPICv1probeID), REQUIRED_MANIFEST_COLS, drop = FALSE]
  if (nrow(epic1) == 0L) {
    stop("No EPICv1-compatible rows found. Check EPICv1probeID.", call. = FALSE)
  }

  name_counts <- table(epic1$Name)
  duplicated_names <- names(name_counts)[name_counts > 1L]

  unique_rows <- epic1[!epic1$Name %in% duplicated_names, , drop = FALSE]
  unique_rows$score <- NA_integer_
  unique_rows$all_match <- NA_integer_
  unique_rows$selection_reason <- "unique_manifest_row"
  unique_rows$message <- NA_character_

  dup_rows <- epic1[epic1$Name %in% duplicated_names, , drop = FALSE]
  complete_dup <- dup_rows[has_complete_recommendations(dup_rows), , drop = FALSE]

  excluded_df <- empty_excluded()
  if (nrow(dup_rows) > 0L) {
    scored_names <- unique(complete_dup$Name)
    excluded_names <- setdiff(duplicated_names, scored_names)
    if (length(excluded_names) > 0L) {
      excluded_src <- dup_rows[dup_rows$Name %in% excluded_names, , drop = FALSE]
      excluded_split <- split(excluded_src, excluded_src$Name)
      excluded_df <- do.call(rbind, lapply(excluded_split, function(group_df) {
        data.frame(
          EPICv1probeID = group_df$EPICv1probeID[1L],
          Name = group_df$Name[1L],
          n_replicates = nrow(group_df),
          n_with_complete_recommendations = 0L,
          candidate_IlmnIDs = paste(group_df$IlmnID, collapse = ";"),
          metadata_category = "excluded_no_complete_recommendations",
          reason = paste0(
            "No EPICv2 replicate has all three Rep_results_by_* fields filled; ",
            "the target cannot be scored and is omitted from the reference."
          ),
          stringsAsFactors = FALSE
        )
      }))
      rownames(excluded_df) <- NULL
    }
  }

  winners <- unique_rows[0, , drop = FALSE]
  default_df <- empty_default_selected()
  if (nrow(complete_dup) > 0L) {
    complete_dup$score <- score_replicate(complete_dup)
    complete_dup$all_match <- is_unanimous_sensitivity_or_superior(complete_dup)
    complete_dup <- complete_dup[
      order(complete_dup$EPICv1probeID, -complete_dup$all_match, -complete_dup$score, complete_dup$IlmnID),
      ,
      drop = FALSE
    ]
    winners <- complete_dup[!duplicated(complete_dup$EPICv1probeID), , drop = FALSE]
    winners$selection_reason <- ifelse(
      winners$all_match == 1L,
      "unanimous_sensitivity_or_superior",
      ifelse(
        winners$score > 0L,
        "highest_positive_recommendation_score",
        "default_selected_manifest_order"
      )
    )
    winners$message <- ifelse(
      winners$all_match == 0L & winners$score == 0L,
      "no sufficient evidence",
      NA_character_
    )

    default_winners <- winners[!is.na(winners$message), , drop = FALSE]
    if (nrow(default_winners) > 0L) {
      candidate_map <- tapply(dup_rows$IlmnID, dup_rows$EPICv1probeID, paste, collapse = ";")
      n_map <- table(dup_rows$EPICv1probeID)
      default_df <- data.frame(
        EPICv1probeID = default_winners$EPICv1probeID,
        Name = default_winners$Name,
        selected_IlmnID = default_winners$IlmnID,
        Rep_results_by_NAME = default_winners$Rep_results_by_NAME,
        Rep_results_by_SEQUENCE = default_winners$Rep_results_by_SEQUENCE,
        Rep_results_by_LOCATION = default_winners$Rep_results_by_LOCATION,
        score = default_winners$score,
        all_match = default_winners$all_match,
        selection_reason = default_winners$selection_reason,
        message = default_winners$message,
        n_replicates = as.integer(n_map[default_winners$EPICv1probeID]),
        candidate_IlmnIDs = unname(candidate_map[default_winners$EPICv1probeID]),
        metadata_category = "default_selected_insufficient_score",
        reason = paste0(
          "Recommendations are present, but no replicate received a positive score. ",
          "The first remaining IlmnID after ranking was kept."
        ),
        stringsAsFactors = FALSE
      )
    }
  }

  keep_cols <- c(
    "IlmnID", "EPICv1probeID", "Name", REP_COLS,
    "selection_reason", "score", "all_match", "message"
  )
  reference <- rbind(
    unique_rows[, keep_cols, drop = FALSE],
    winners[, keep_cols, drop = FALSE]
  )
  reference <- reference[order(reference$EPICv1probeID), , drop = FALSE]
  rownames(reference) <- NULL

  if (anyDuplicated(reference$EPICv1probeID) > 0L || anyDuplicated(reference$IlmnID) > 0L) {
    stop("Reference is not one-to-one after selection.", call. = FALSE)
  }

  list(
    reference = reference,
    excluded = excluded_df,
    default_selected = default_df,
    summary = list(
      n_manifest_rows = nrow(manifest),
      n_epicv1_compatible_rows = nrow(epic1),
      n_unique_targets = length(unique(epic1$EPICv1probeID)),
      n_unique_name_targets = nrow(unique_rows),
      n_duplicated_name_groups = length(duplicated_names),
      n_reference_rows = nrow(reference),
      n_excluded = nrow(excluded_df),
      n_default_selected = nrow(default_df)
    )
  )
}

write_reference_outputs <- function(result, output_dir) {
  metadata_dir <- file.path(output_dir, "metadata")
  dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)

  write.csv(result$reference, file.path(output_dir, "epicv1v2_reference.csv"), row.names = FALSE)
  write.csv(result$excluded, file.path(metadata_dir, "excluded_targets.csv"), row.names = FALSE)
  write.csv(result$default_selected, file.path(metadata_dir, "default_selected_targets.csv"), row.names = FALSE)

  summary_lines <- c(
    "EPICv1-EPICv2 reference generation summary",
    "==========================================",
    paste0("Manifest rows: ", result$summary$n_manifest_rows),
    paste0("EPICv1-compatible rows: ", result$summary$n_epicv1_compatible_rows),
    paste0("Unique EPICv1 targets: ", result$summary$n_unique_targets),
    paste0("Unique-name targets kept without scoring: ", result$summary$n_unique_name_targets),
    paste0("Duplicated-name groups: ", result$summary$n_duplicated_name_groups),
    paste0("Reference rows written: ", result$summary$n_reference_rows),
    paste0("Excluded duplicated targets: ", result$summary$n_excluded),
    paste0("Default-selected duplicated targets: ", result$summary$n_default_selected)
  )
  writeLines(summary_lines, file.path(metadata_dir, "reference_generation_summary.txt"))
  invisible(summary_lines)
}

parse_manifest_arg <- function(args, root) {
  if ("--example" %in% args) {
    return(default_manifest_path(root, prefer_example = TRUE))
  }
  idx <- match("--manifest", args)
  if (!is.na(idx)) {
    if (idx >= length(args)) {
      stop("Missing value for --manifest", call. = FALSE)
    }
    return(args[idx + 1L])
  }
  default_manifest_path(root)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if ("--help" %in% args) {
    cat(
      "Usage:\n",
      "  Rscript scripts/01_build_reference.R\n",
      "  Rscript scripts/01_build_reference.R --manifest PATH\n",
      "  Rscript scripts/01_build_reference.R --example\n",
      sep = ""
    )
    quit(status = 0)
  }

  root <- demo_root()
  manifest_path <- parse_manifest_arg(args, root)
  output_dir <- file.path(root, "output")
  message("Reading manifest: ", manifest_path)
  result <- build_epic_reference(read_manifest(manifest_path))
  cat(paste(write_reference_outputs(result, output_dir), collapse = "\n"), "\n")
}
