#!/usr/bin/env Rscript
# ==============================================================================
# run_all.R
# Sequential Reproducible Pipeline Runner (Scripts 01 through 06)
# Usage:
#   Rscript scripts/run_all.R            # Run full analysis from raw/ or existing data
#   Rscript scripts/run_all.R --download # Download primary datasets first, then run
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")

args <- commandArgs(trailingOnly = TRUE)
run_step <- function(script_name) {
  path <- file.path("scripts", script_name)
  if (!file.exists(path)) stop("Missing script: ", path)
  t0 <- proc.time()[["elapsed"]]
  message(sprintf("\n>>> Running %s ...", script_name))
  st <- system2("Rscript", args = shQuote(path))
  if (!identical(st, 0L)) stop("ABORT: ", script_name, " exited with status ", st)
  message(sprintf("<<< Finished %s (%.1f s)", script_name, proc.time()[["elapsed"]] - t0))
}

if ("--download" %in% args || !file.exists(file.path(RAW_DIR, "checksums.sha256"))) {
  run_step("00_download_data.R")
}

steps <- c(
  "01_qc_and_preprocess.R",
  "02_mycn157_scoring.R",
  "03_correlation_and_mycn157.R",
  "04_survival_cox_km.R",
  "05_export_supplementary_tables.R",
  "06_generate_submission_figures.R"
)

for (s in steps) run_step(s)
message("\nPipeline completed successfully. Outputs saved in tables/ and figures/.")
