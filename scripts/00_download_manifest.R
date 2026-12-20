#!/usr/bin/env Rscript
# Download the public Peters et al. 2024 expanded EPICv2 manifest.
# The file is about 1.2 GB and is not stored in this GitHub repository.

FULL_MANIFEST_NAME <- "12864_2024_10027_MOESM4_ESM.csv"
MANIFEST_URL <- paste0(
  "https://static-content.springer.com/esm/",
  "art%3A10.1186%2Fs12864-024-10027-5/MediaObjects/",
  FULL_MANIFEST_NAME
)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
root <- if (length(file_arg) == 1L) {
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg)), ".."))
} else {
  normalizePath(getwd())
}

dest <- file.path(root, "data", FULL_MANIFEST_NAME)
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)

if (file.exists(dest) && file.info(dest)$size > 1e9) {
  cat("Manifest already present:", dest, "\n")
  quit(status = 0)
}

cat("Downloading public Peters et al. 2024 manifest\n")
cat("URL:", MANIFEST_URL, "\n")
cat("Destination:", dest, "\n")

ok <- tryCatch(
  {
    utils::download.file(MANIFEST_URL, destfile = dest, mode = "wb", quiet = FALSE)
    TRUE
  },
  error = function(e) {
    message("Download failed: ", conditionMessage(e))
    FALSE
  }
)

if (!ok || !file.exists(dest) || file.info(dest)$size < 1e9) {
  if (file.exists(dest)) unlink(dest)
  stop(
    "Could not download the full manifest. Get Additional file 4 from\n",
    "  https://doi.org/10.1186/s12864-024-10027-5\n",
    "or\n",
    "  https://doi.org/10.6084/m9.figshare.26689694\n",
    "and save it as data/", FULL_MANIFEST_NAME,
    call. = FALSE
  )
}

cat("Download complete:", dest, "\n")
cat("File size (GB):", round(file.info(dest)$size / 1e9, 2), "\n")
