# ==============================================================================
# config.R
# Shared relative paths and clinical metadata locations for the analysis pipeline
# ==============================================================================

# Ensure working directory is the repository root (contains scripts/ and resources/)
if (!dir.exists("scripts") && dir.exists("../scripts")) {
  setwd("..")
}
if (!dir.exists("scripts")) {
  stop("Run scripts from the repository root or scripts/ directory.")
}

RAW_DIR   <- "raw"
RES_DIR   <- "resources"
CLEAN_DIR <- "data_clean"
QC_DIR    <- "qc_logs"
TAB_DIR   <- "tables"
FIG_DIR   <- "figures"

# Optional external clinical metadata CSVs (override via environment variables if needed)
# - SEQC_CLINICAL_CSV: patient-level MNA & INSS stage from GSE49710 / Zhang et al. 2015
# - VERSTEEG_CLINICAL_CSV: patient-level clinical/survival CSV from R2 (http://r2.amc.nl)
SEQC_CLINICAL_CSV     <- Sys.getenv("SEQC_CLINICAL_CSV",     unset = file.path(RAW_DIR, "SEQC_clinical.csv"))
VERSTEEG_CLINICAL_CSV <- Sys.getenv("VERSTEEG_CLINICAL_CSV", unset = file.path(RAW_DIR, "Versteeg_clinical.csv"))

ensure_dirs <- function(...) {
  for (d in c(...)) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
}
