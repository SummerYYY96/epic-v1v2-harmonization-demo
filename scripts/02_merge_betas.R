#!/usr/bin/env Rscript
# Merge preprocessed EPICv1 and EPICv2 beta-value matrices with a static reference.
#
# Inputs:
#   tablev1     rows = EPICv1 probe IDs, columns = samples
#   tablev2     rows = EPICv2 IlmnID values, columns = samples
#   reference   columns IlmnID and EPICv1probeID
#
# Output:
#   rows = harmonized EPICv1 probe IDs
#   columns = EPICv1 samples followed by EPICv2 samples
#
# Probe scoring is not repeated here. The reference table is the source of truth.

validate_beta_matrix <- function(x, arg_name) {
  if (!is.matrix(x) && !is.data.frame(x)) {
    stop(arg_name, " must be a matrix or data.frame.", call. = FALSE)
  }
  x <- as.matrix(x)
  if (is.null(rownames(x)) || any(rownames(x) == "")) {
    stop(arg_name, " must have non-empty probe row names.", call. = FALSE)
  }
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("sample_", seq_len(ncol(x)))
  }
  storage.mode(x) <- "double"
  x
}

validate_reference <- function(reference) {
  if (!is.data.frame(reference)) {
    stop("reference must be a data.frame.", call. = FALSE)
  }
  required <- c("IlmnID", "EPICv1probeID")
  missing <- setdiff(required, colnames(reference))
  if (length(missing) > 0L) {
    stop("reference is missing column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }
  ref <- unique(reference[, required, drop = FALSE])
  if (any(ref$IlmnID == "" | ref$EPICv1probeID == "", na.rm = TRUE)) {
    stop("reference contains empty IlmnID or EPICv1probeID values.", call. = FALSE)
  }
  if (anyDuplicated(ref$EPICv1probeID) > 0L || anyDuplicated(ref$IlmnID) > 0L) {
    stop("reference must contain one IlmnID per EPICv1probeID.", call. = FALSE)
  }
  ref
}

load_beta_matrix <- function(path) {
  ext <- tolower(tools::file_ext(path))
  obj <- switch(
    ext,
    csv = as.matrix(read.csv(path, row.names = 1L, check.names = FALSE)),
    rds = readRDS(path),
    stop("Unsupported beta file: ", path, call. = FALSE)
  )
  validate_beta_matrix(obj, basename(path))
}

load_reference_table <- function(path) {
  ext <- tolower(tools::file_ext(path))
  obj <- switch(
    ext,
    csv = read.csv(path, stringsAsFactors = FALSE),
    rds = readRDS(path),
    stop("Unsupported reference file: ", path, call. = FALSE)
  )
  validate_reference(obj)
}

merge_epicv1v2_betas <- function(
    tablev1,
    tablev2,
    reference,
    probe_join = c("inner", "union"),
    fill_value = NA_real_) {
  probe_join <- match.arg(probe_join)
  v1 <- validate_beta_matrix(tablev1, "tablev1")
  v2 <- validate_beta_matrix(tablev2, "tablev2")
  ref <- validate_reference(reference)

  shared_samples <- intersect(colnames(v1), colnames(v2))
  if (length(shared_samples) > 0L) {
    warning(
      "Sample names overlap between v1 and v2: ",
      paste(shared_samples, collapse = ", "),
      call. = FALSE
    )
  }

  v2_available <- intersect(rownames(v2), ref$IlmnID)
  ref_used <- ref[match(v2_available, ref$IlmnID), , drop = FALSE]
  v2_harmonized <- v2[v2_available, , drop = FALSE]
  rownames(v2_harmonized) <- ref_used$EPICv1probeID

  if (anyDuplicated(rownames(v2_harmonized)) > 0L) {
    stop("Harmonized v2 matrix contains duplicate EPICv1 probe IDs.", call. = FALSE)
  }

  v1_probes <- intersect(rownames(v1), rownames(v2_harmonized))
  if (probe_join == "inner") {
    merged_probes <- v1_probes
  } else {
    merged_probes <- sort(unique(c(rownames(v1), rownames(v2_harmonized))))
  }
  if (length(merged_probes) == 0L) {
    stop("No probes remain after harmonization.", call. = FALSE)
  }

  v1_out <- matrix(
    fill_value,
    nrow = length(merged_probes),
    ncol = ncol(v1),
    dimnames = list(merged_probes, colnames(v1))
  )
  v1_keep <- intersect(merged_probes, rownames(v1))
  v1_out[v1_keep, ] <- v1[v1_keep, , drop = FALSE]

  v2_out <- matrix(
    fill_value,
    nrow = length(merged_probes),
    ncol = ncol(v2),
    dimnames = list(merged_probes, colnames(v2))
  )
  v2_keep <- intersect(merged_probes, rownames(v2_harmonized))
  v2_out[v2_keep, ] <- v2_harmonized[v2_keep, , drop = FALSE]

  merged <- cbind(v1_out, v2_out)
  summary <- list(
    n_v1_samples = ncol(v1),
    n_v2_samples = ncol(v2),
    n_reference_rows = nrow(ref),
    n_v2_rows_matched = length(v2_available),
    n_v1_rows_matched = length(v1_probes),
    n_output_probes = length(merged_probes),
    probe_join = probe_join,
    v2_probes_unmatched = length(setdiff(rownames(v2), ref$IlmnID)),
    v1_probes_not_in_reference = length(setdiff(rownames(v1), ref$EPICv1probeID))
  )

  list(beta = merged, summary = summary)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 0L || "--help" %in% args) {
    cat(
      "Usage:\n",
      "  Rscript scripts/02_merge_betas.R --v1 PATH --v2 PATH --reference PATH --output PATH\n",
      sep = ""
    )
    quit(status = 0)
  }

  get_arg <- function(flag) {
    idx <- match(flag, args)
    if (is.na(idx) || idx >= length(args)) stop("Missing value for ", flag, call. = FALSE)
    args[idx + 1L]
  }

  result <- merge_epicv1v2_betas(
    tablev1 = load_beta_matrix(get_arg("--v1")),
    tablev2 = load_beta_matrix(get_arg("--v2")),
    reference = load_reference_table(get_arg("--reference"))
  )
  output <- get_arg("--output")
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  write.csv(result$beta, output, row.names = TRUE)
  cat("Merged beta matrix written to:", output, "\n")
  cat("Output probes:", result$summary$n_output_probes, "\n")
}
