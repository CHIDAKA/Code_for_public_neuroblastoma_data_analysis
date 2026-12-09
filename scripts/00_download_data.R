#!/usr/bin/env Rscript
# ==============================================================================
# 00_download_data.R
# Download official primary datasets (SEQC GSE62564, TARGET cBioPortal, Versteeg GSE16476 + GPL570)
# Usage: Rscript scripts/00_download_data.R
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
ensure_dirs(RAW_DIR, file.path(RAW_DIR, "nbl_target_2018_pub"), QC_DIR)

options(repos = c(CRAN = "https://cloud.r-project.org"))
options(timeout = max(600, getOption("timeout")))

# 1. Verify required R packages ------------------------------------------------
required_pkgs <- c(
  "data.table", "dplyr", "tidyr", "stringr",
  "survival", "ppcor", "ggplot2", "patchwork", "ggsurvfit", "scales", "openxlsx"
)
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing required R packages: ", paste(missing_pkgs, collapse = ", "))
}

# 2. Checksum & download helpers -----------------------------------------------
checksum_file <- file.path(RAW_DIR, "checksums.sha256")
existing_sums <- list()
if (file.exists(checksum_file)) {
  for (ln in readLines(checksum_file, warn = FALSE)) {
    parts <- strsplit(trimws(ln), "\\s+")[[1]]
    if (length(parts) >= 2) existing_sums[[parts[2]]] <- parts[1]
  }
}

compute_sha256 <- function(path) {
  if (nzchar(Sys.which("shasum"))) {
    out <- system2("shasum", args = c("-a", "256", shQuote(path)), stdout = TRUE)
  } else if (nzchar(Sys.which("sha256sum"))) {
    out <- system2("sha256sum", args = shQuote(path), stdout = TRUE)
  } else {
    stop("Neither 'shasum' nor 'sha256sum' is available on PATH.")
  }
  strsplit(trimws(out[1]), "\\s+")[[1]][1]
}

download_with_fallback <- function(urls, dest_path, rel_key) {
  if (file.exists(dest_path) && file.info(dest_path)$size > 0) {
    cur_sha <- compute_sha256(dest_path)
    if (!is.null(existing_sums[[rel_key]]) && identical(cur_sha, existing_sums[[rel_key]])) {
      message("Skipping verified cached file: ", dest_path)
      return(list(file = rel_key, status = "CACHED_OK", sha256 = cur_sha, url = "cached"))
    }
  }
  for (u in urls) {
    message("Downloading: ", u, " -> ", dest_path)
    st <- tryCatch(
      system2("curl", args = c("-fL", "--retry", "3", "--connect-timeout", "30",
                               "-o", shQuote(dest_path), shQuote(u))),
      error = function(e) 1L
    )
    if (identical(st, 0L) && file.exists(dest_path) && file.info(dest_path)$size > 0) {
      return(list(file = rel_key, status = "DOWNLOADED_OK", sha256 = compute_sha256(dest_path), url = u))
    }
  }
  stop("All download URLs failed for: ", dest_path)
}

# 3. Official public datasets --------------------------------------------------
targets <- list(
  list(
    rel_key = "GSE62564_SEQC_NB_RNA-Seq_log2RPM.txt.gz",
    dest    = file.path(RAW_DIR, "GSE62564_SEQC_NB_RNA-Seq_log2RPM.txt.gz"),
    urls    = c("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE62nnn/GSE62564/suppl/GSE62564_SEQC_NB_RNA-Seq_log2RPM.txt.gz")
  ),
  list(
    rel_key = "GSE62564_series_matrix.txt.gz",
    dest    = file.path(RAW_DIR, "GSE62564_series_matrix.txt.gz"),
    urls    = c("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE62nnn/GSE62564/matrix/GSE62564_series_matrix.txt.gz")
  ),
  list(
    rel_key = "nbl_target_2018_pub.tar.gz",
    dest    = file.path(RAW_DIR, "nbl_target_2018_pub.tar.gz"),
    urls    = c(
      "https://datahub.assets.cbioportal.org/nbl_target_2018_pub.tar.gz",
      "https://cbioportal-datahub.s3.amazonaws.com/nbl_target_2018_pub.tar.gz"
    )
  ),
  list(
    rel_key = "GSE16476_series_matrix.txt.gz",
    dest    = file.path(RAW_DIR, "GSE16476_series_matrix.txt.gz"),
    urls    = c("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE16nnn/GSE16476/matrix/GSE16476_series_matrix.txt.gz")
  ),
  list(
    rel_key = "GPL570.annot.gz",
    dest    = file.path(RAW_DIR, "GPL570.annot.gz"),
    urls    = c(
      "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
      "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570&targ=self&form=text&view=full"
    )
  )
)

log_rows <- lapply(targets, function(item) download_with_fallback(item$urls, item$dest, item$rel_key))

targ_tar <- file.path(RAW_DIR, "nbl_target_2018_pub.tar.gz")
targ_dir <- file.path(RAW_DIR, "nbl_target_2018_pub")
if (file.exists(targ_tar)) {
  message("Extracting TARGET tarball into ", targ_dir)
  untar(targ_tar, exdir = targ_dir)
}

# Record checksums
all_raw <- sort(list.files(RAW_DIR, recursive = TRUE, full.names = TRUE))
all_raw <- all_raw[basename(all_raw) != "checksums.sha256"]
sha_lines <- vapply(all_raw, function(f) {
  paste0(compute_sha256(f), "  ", sub(paste0("^", normalizePath(RAW_DIR), "/"), "", normalizePath(f)))
}, character(1))
writeLines(sha_lines, con = checksum_file)
message("Download verification complete. Checksums written to ", checksum_file)
