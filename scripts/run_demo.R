#!/usr/bin/env Rscript
# End-to-end demo of EPICv1-EPICv2 harmonization.
# Probe annotation can come from the full public Peters et al. 2024 manifest.
# Beta values stay synthetic so the walkthrough needs no study samples.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
root <- if (length(file_arg) == 1L) {
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg)), ".."))
} else {
  normalizePath(getwd())
}
cli_args <- commandArgs(trailingOnly = TRUE)

source(file.path(root, "scripts", "01_build_reference.R"))
source(file.path(root, "scripts", "02_merge_betas.R"))

output_dir <- file.path(root, "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

manifest_path <- parse_manifest_arg(cli_args, root)
using_full_manifest <- grepl(FULL_MANIFEST_NAME, basename(manifest_path), fixed = TRUE)

cat("EPICv1-EPICv2 harmonization demo\n")
cat("================================\n\n")
cat("Manifest:", manifest_path, "\n")
if (!using_full_manifest) {
  cat(
    "Using the small public excerpt. For the full Peters et al. 2024 manifest, run:\n",
    "  Rscript scripts/00_download_manifest.R\n\n",
    sep = ""
  )
}

# ---- 1. Build the static reference ------------------------------------------
message("Reading manifest...")
manifest <- read_manifest(manifest_path)
built <- build_epic_reference(manifest)
write_reference_outputs(built, output_dir)

cat("Step 1. Choose one EPICv2 probe for each EPICv1-compatible target\n")
print(unlist(built$summary))
cat("\nExample selections:\n")
print(utils::head(built$reference[, c("EPICv1probeID", "IlmnID", "selection_reason", "score", "all_match")], 8L))
if (nrow(built$excluded) > 0L) {
  cat("\nExample excluded targets:\n")
  print(utils::head(built$excluded[, c("EPICv1probeID", "candidate_IlmnIDs")], 5L))
}
cat("\n")

# ---- 2. Create synthetic beta matrices --------------------------------------
# Values are invented for illustration. They are not measured methylation data.
# Only a small probe subset is simulated, even when the full manifest is used.
set.seed(42)

teaching_targets <- c(
  "cg00000029", "cg00000109",
  "cg00002033", "cg00002426",
  "cg01239200", "cg01341123", "cg02802904",
  "cg00039385",
  "cg00051979", "cg00161791"
)
available_targets <- intersect(teaching_targets, unique(manifest$EPICv1probeID[!is.na(manifest$EPICv1probeID)]))
if (length(available_targets) == 0L) {
  available_targets <- utils::head(built$reference$EPICv1probeID, 8L)
}

demo_manifest <- manifest[
  !is.na(manifest$EPICv1probeID) & manifest$EPICv1probeID %in% available_targets,
  ,
  drop = FALSE
]
v1_probes <- unique(demo_manifest$EPICv1probeID)
v2_probes <- c(demo_manifest$IlmnID, "cgV2ONLY_TC21")
centers <- setNames(seq(0.18, 0.82, length.out = length(v1_probes)), v1_probes)
selected_ids <- built$reference$IlmnID

draw_beta <- function(center) {
  pmin(pmax(rnorm(1L, mean = center, sd = 0.015), 0.01), 0.99)
}

tablev1 <- matrix(
  NA_real_,
  nrow = length(v1_probes),
  ncol = 2L,
  dimnames = list(v1_probes, c("demo_A_v1", "demo_B_v1"))
)
for (probe in v1_probes) {
  tablev1[probe, ] <- c(draw_beta(centers[[probe]]), draw_beta(centers[[probe]]))
}

tablev2 <- matrix(
  NA_real_,
  nrow = length(v2_probes),
  ncol = 2L,
  dimnames = list(v2_probes, c("demo_A_v2", "demo_B_v2"))
)
for (ilmn in v2_probes) {
  target <- sub("_[A-Z]{2}[0-9]+$", "", ilmn)
  if (ilmn == "cgV2ONLY_TC21" || !target %in% names(centers)) {
    center <- 0.50
  } else if (ilmn %in% selected_ids) {
    center <- centers[[target]]
  } else {
    center <- min(centers[[target]] + 0.25, 0.95)
  }
  tablev2[ilmn, ] <- c(draw_beta(center), draw_beta(center))
}

write.csv(tablev1, file.path(output_dir, "synthetic_epicv1_betas.csv"))
write.csv(tablev2, file.path(output_dir, "synthetic_epicv2_betas.csv"))

cat("Step 2. Synthetic input matrices using real probe IDs from the manifest\n")
cat("EPICv1 rows use EPICv1 probe IDs:\n")
print(round(tablev1, 3))
cat("\nEPICv2 rows use replicate IlmnIDs:\n")
print(round(tablev2, 3))
cat("\n")

# ---- 3. Merge with the reference built above --------------------------------
merged <- merge_epicv1v2_betas(tablev1, tablev2, built$reference, probe_join = "inner")
write.csv(merged$beta, file.path(output_dir, "merged_betas.csv"))

cat("Step 3. Harmonized matrix, rows renamed to EPICv1 probe IDs\n")
print(round(merged$beta, 3))
cat("\nMerge summary:\n")
print(unlist(merged$summary))
cat("\n")

# ---- 4. Toy paired comparison ----------------------------------------------
paired_diff <- abs(merged$beta[, "demo_A_v1"] - merged$beta[, "demo_A_v2"])
cat("Step 4. Absolute beta difference for synthetic pair demo_A after harmonization\n")
print(round(paired_diff, 3))
cat("Median absolute difference:", round(median(paired_diff), 3), "\n\n")

cat("Wrote demo outputs to:", output_dir, "\n")
cat("Beta values in this demo are synthetic. Probe IDs come from public annotation.\n")
