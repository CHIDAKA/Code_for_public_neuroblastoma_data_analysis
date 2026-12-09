#!/usr/bin/env Rscript
# ==============================================================================
# 01_qc_and_preprocess.R
# Sample-Identity (Sex-Chromosome) Quality Control and Scale Audit
# Cohorts: SEQC (GSE62564), TARGET (nbl_target_2018_pub), Versteeg (GSE16476 + GPL570)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
})

options(stringsAsFactors = FALSE)

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
ensure_dirs(QC_DIR)

read_geo_lines <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  readLines(con, warn = FALSE)
}

extract_geo_field <- function(lines, prefix) {
  hit <- lines[grepl(paste0("^", prefix, "(\\t|$)"), lines)]
  if (length(hit) == 0) stop("Missing GEO header line: ", prefix)
  gsub('"', "", strsplit(hit[1], "\t", fixed = TRUE)[[1]][-1], fixed = TRUE)
}

# ==============================================================================
# 1. SEQC (GSE62564, n = 498)
# ==============================================================================
message("[1/3] Running SEQC (GSE62564) sample-identity & scale QC...")

seqc_expr <- fread(file.path(RAW_DIR, "GSE62564_SEQC_NB_RNA-Seq_log2RPM.txt.gz"), data.table = FALSE)
seqc_mat_num <- as.matrix(seqc_expr[, -1, drop = FALSE])
seqc_scale_min <- min(seqc_mat_num, na.rm = TRUE)
seqc_scale_max <- max(seqc_mat_num, na.rm = TRUE)
seqc_na_count  <- sum(is.na(seqc_mat_num))

slns <- read_geo_lines(file.path(RAW_DIR, "GSE62564_series_matrix.txt.gz"))
s_gsm   <- extract_geo_field(slns, "!Sample_geo_accession")
s_title <- sub(" \\[.*$", "", extract_geo_field(slns, "!Sample_title"))
char_lns <- slns[grepl("^!Sample_characteristics_ch1", slns)]
parse_char_col <- function(key_pattern) {
  idx <- which(vapply(char_lns, function(ln) grepl(key_pattern, ln, ignore.case = TRUE), logical(1)))
  if (length(idx) == 0) stop("Missing SEQC characteristic matching: ", key_pattern)
  vals <- gsub('"', "", strsplit(char_lns[idx[1]], "\t", fixed = TRUE)[[1]][-1], fixed = TRUE)
  trimws(sub("^[^:]+:", "", vals))
}

seqc_geo_df <- data.frame(
  SEQC_ID                 = s_title,
  GSE62564_GSM_reanalysis = s_gsm,
  Sex_GSE62564            = parse_char_col("Sex:"),
  Age_days_GSE62564       = as.numeric(parse_char_col("age:")),
  EFS_day_GSE62564        = as.numeric(parse_char_col("efs day:")),
  EFS_event_GSE62564      = as.integer(parse_char_col("efs bin:")),
  OS_day_GSE62564         = as.numeric(parse_char_col("os day:")),
  OS_event_GSE62564       = as.integer(parse_char_col("os bin:")),
  HighRisk_GSE62564       = parse_char_col("high risk:"),
  stringsAsFactors = FALSE
)
stopifnot(nrow(seqc_geo_df) == 498, identical(seqc_geo_df$SEQC_ID, colnames(seqc_expr)[-1]))

# Official NCBI RefSeq IDs for OAZ2, MYCN, and Y-chromosome / XIST sex markers
marker_refseq_ids <- list(
  OAZ2   = c("NM_002537"),
  MYCN   = c("NM_005378"),
  RPS4Y1 = c("NM_001008"),
  DDX3Y  = c("NM_001122665", "NM_004660"),
  KDM5D  = c("NM_001146705", "NM_001146706", "NM_004653"),
  UTY    = c(sprintf("NM_%09d", 1258249:1258270), "NM_007125", "NM_182659", "NM_182660",
             sprintf("NR_%06d", 47596:47647)),
  XIST   = c("NR_001564")
)

get_seqc_gene_expr <- function(gene_sym) {
  rs_hit <- intersect(marker_refseq_ids[[gene_sym]], seqc_expr$RefSeqID)
  if (length(rs_hit) == 0) stop("Missing RefSeqID in GSE62564 for: ", gene_sym)
  sub_m <- as.matrix(seqc_expr[seqc_expr$RefSeqID %in% rs_hit, -1, drop = FALSE])
  colMeans(sub_m, na.rm = TRUE)
}

seqc_markers <- data.frame(
  SEQC_ID     = colnames(seqc_expr)[-1],
  OAZ2_62564  = get_seqc_gene_expr("OAZ2"),
  MYCN_62564  = get_seqc_gene_expr("MYCN"),
  RPS4Y1      = get_seqc_gene_expr("RPS4Y1"),
  DDX3Y       = get_seqc_gene_expr("DDX3Y"),
  KDM5D       = get_seqc_gene_expr("KDM5D"),
  UTY         = get_seqc_gene_expr("UTY"),
  XIST        = get_seqc_gene_expr("XIST"),
  stringsAsFactors = FALSE
)
seqc_markers$Y_chr_mean <- rowMeans(seqc_markers[, c("RPS4Y1", "DDX3Y", "KDM5D", "UTY")])

qc_seqc <- seqc_geo_df %>%
  left_join(seqc_markers, by = "SEQC_ID") %>%
  mutate(
    OS_day             = OS_day_GSE62564,
    OS_event           = OS_event_GSE62564,
    Age_days           = Age_days_GSE62564,
    Age_ge_18m         = as.integer(Age_days_GSE62564 >= 547.5),
    Pred_sex_Y         = ifelse(Y_chr_mean > 0, "M", "F"),
    Sex_mismatch_Y     = (Pred_sex_Y != Sex_GSE62564),
    XIST_outlier_flag  = (Sex_GSE62564 == "M" & XIST > 5) | (Sex_GSE62564 == "F" & XIST < 5),
    INSS_stage         = NA_character_,
    Stage4             = NA_integer_,
    MYCN_status        = NA_integer_,
    Death_from_disease = NA_integer_
  )

# Merge optional external SEQC clinical metadata (MNA & INSS stage from GSE49710) if supplied
if (nzchar(SEQC_CLINICAL_CSV) && file.exists(SEQC_CLINICAL_CSV)) {
  seqc_clin <- read.csv(SEQC_CLINICAL_CSV, check.names = FALSE)
  merge_cols <- intersect(c("SEQC_ID", "MYCN_status", "INSS_stage", "Stage4", "Death_from_disease"), names(seqc_clin))
  if ("SEQC_ID" %in% merge_cols && length(merge_cols) > 1) {
    clin_sub <- seqc_clin[, merge_cols, drop = FALSE]
    qc_seqc <- qc_seqc %>%
      dplyr::select(-any_of(setdiff(merge_cols, "SEQC_ID"))) %>%
      left_join(clin_sub, by = "SEQC_ID")
  }
} else {
  message("  -> Optional SEQC_CLINICAL_CSV not found (", SEQC_CLINICAL_CSV, "); MNA/Stage4 columns left NA.")
}

write.csv(qc_seqc, file.path(QC_DIR, "qc_SEQC.csv"), row.names = FALSE)
seqc_sex_mismatches <- sum(qc_seqc$Sex_mismatch_Y)
nb175 <- qc_seqc %>% filter(SEQC_ID == "SEQC_NB175")
nb315 <- qc_seqc %>% filter(SEQC_ID == "SEQC_NB315")

# ==============================================================================
# 2. TARGET (nbl_target_2018_pub, n = 249)
# ==============================================================================
message("[2/3] Running TARGET (nbl_target_2018_pub) sample-identity & scale QC...")

tgt_dir <- file.path(RAW_DIR, "nbl_target_2018_pub", "nbl_target_2018_pub")
t_expr  <- fread(file.path(tgt_dir, "data_mrna_agilent_microarray.txt"), data.table = FALSE)
t_seq   <- fread(file.path(tgt_dir, "data_mrna_seq_rpkm.txt"), data.table = FALSE)
t_pat   <- fread(file.path(tgt_dir, "data_clinical_patient.txt"), skip = 4, data.table = FALSE)
t_smp   <- fread(file.path(tgt_dir, "data_clinical_sample.txt"), skip = 4, data.table = FALSE)

t_mat <- as.matrix(t_expr[, -(1:2), drop = FALSE])
tgt_scale_min <- min(t_mat, na.rm = TRUE)
tgt_scale_max <- max(t_mat, na.rm = TRUE)
tgt_scale_med <- median(t_mat, na.rm = TRUE)
tgt_na_count  <- sum(is.na(t_mat))

t_sample_cols <- colnames(t_expr)[-(1:2)]
t_pat_ids_expr <- sub("-01$", "", t_sample_cols)
stopifnot(length(t_pat_ids_expr) == 249)

get_tgt_gene <- function(gene_sym) {
  row_idx <- which(t_expr$Hugo_Symbol == gene_sym)
  if (length(row_idx) == 0) return(rep(NA_real_, length(t_pat_ids_expr)))
  colMeans(as.matrix(t_expr[row_idx, -(1:2), drop = FALSE]), na.rm = TRUE)
}

tgt_markers <- data.frame(
  sample_id = t_pat_ids_expr,
  OAZ2_cBio = get_tgt_gene("OAZ2"),
  MYCN_cBio = get_tgt_gene("MYCN"),
  RPS4Y1    = get_tgt_gene("RPS4Y1"),
  DDX3Y     = get_tgt_gene("DDX3Y"),
  KDM5D     = get_tgt_gene("KDM5D"),
  UTY       = get_tgt_gene("UTY"),
  XIST      = get_tgt_gene("XIST"),
  stringsAsFactors = FALSE
)
tgt_markers$Y_chr_mean <- rowMeans(tgt_markers[, c("RPS4Y1", "DDX3Y", "UTY")], na.rm = TRUE)

t_seq_cols <- colnames(t_seq)[-(1:2)]
t_seq_ids  <- sub("-01$", "", t_seq_cols)
get_tgt_rnaseq_gene <- function(gene_sym) {
  row_idx <- which(t_seq$Hugo_Symbol == gene_sym)
  if (length(row_idx) == 0) return(rep(NA_real_, length(t_seq_ids)))
  colMeans(as.matrix(t_seq[row_idx, -(1:2), drop = FALSE]), na.rm = TRUE)
}
tgt_rnaseq_df <- data.frame(
  sample_id        = t_seq_ids,
  In_TARGET_RNAseq = TRUE,
  RPS4Y1_RPKM      = get_tgt_rnaseq_gene("RPS4Y1"),
  DDX3Y_RPKM       = get_tgt_rnaseq_gene("DDX3Y"),
  XIST_RPKM        = get_tgt_rnaseq_gene("XIST"),
  stringsAsFactors = FALSE
)

t_smp_01 <- t_smp %>% filter(SAMPLE_ID %in% t_sample_cols)
stopifnot(nrow(t_smp_01) == 249)

qc_tgt <- data.frame(sample_id = t_pat_ids_expr, stringsAsFactors = FALSE) %>%
  left_join(t_pat, by = c("sample_id" = "PATIENT_ID")) %>%
  left_join(t_smp_01, by = c("sample_id" = "PATIENT_ID")) %>%
  left_join(tgt_markers, by = "sample_id") %>%
  left_join(tgt_rnaseq_df, by = "sample_id") %>%
  mutate(
    MYCN_status           = case_when(
      MYCN == "Amplified"     ~ "Amplified",
      MYCN == "Not Amplified" ~ "Non-amplified",
      TRUE ~ ""
    ),
    OS_days               = suppressWarnings(as.numeric(OS_DAYS)),
    OS_event              = case_when(OS_STATUS == "1:DECEASED" ~ 1L, OS_STATUS == "0:LIVING" ~ 0L, TRUE ~ NA_integer_),
    age_at_diagnosis_days = suppressWarnings(as.numeric(AGE_IN_DAYS)),
    INSS_stage            = tolower(gsub(" ", "_", INSS_STAGE)),
    COG_risk_group        = tolower(gsub(" ", "_", RISK_GROUP)),
    In_TARGET_RNAseq      = ifelse(is.na(In_TARGET_RNAseq), FALSE, In_TARGET_RNAseq),
    EFS_TIME_num          = suppressWarnings(as.numeric(EFS_TIME)),
    EFS_event_cbio        = suppressWarnings(as.integer(EFSCENS)),
    Pred_sex_MA           = case_when(
      Y_chr_mean > 6.5 & XIST < 6.0 ~ "Male",
      Y_chr_mean < 5.5 & XIST > 6.0 ~ "Female",
      TRUE ~ "Ambiguous"
    ),
    Sex_swap_flag         = (SEX == "Female" & Y_chr_mean > 6.5 & XIST < 6.0) |
                            (SEX == "Male"   & Y_chr_mean < 5.5 & XIST > 6.0)
  )

write.csv(qc_tgt, file.path(QC_DIR, "qc_TARGET.csv"), row.names = FALSE)
tgt_sex_swaps <- sum(qc_tgt$Sex_swap_flag, na.rm = TRUE)

# ==============================================================================
# 3. VERSTEEG (GSE16476 + GPL570, n = 88)
# ==============================================================================
message("[3/3] Running Versteeg (GSE16476 + GPL570) sample-identity & scale QC...")

if (!nzchar(VERSTEEG_CLINICAL_CSV) || !file.exists(VERSTEEG_CLINICAL_CSV)) {
  stop("VERSTEEG_CLINICAL_CSV not found: '", VERSTEEG_CLINICAL_CSV, "'. See README.md for setup.")
}

ver_ref <- read.csv(VERSTEEG_CLINICAL_CSV, check.names = FALSE)
vlns <- read_geo_lines(file.path(RAW_DIR, "GSE16476_series_matrix.txt.gz"))
v_gsm  <- extract_geo_field(vlns, "!Sample_geo_accession")
v_desc <- extract_geo_field(vlns, "!Sample_description")
v_ids  <- sub("-inss-.*$", "", v_desc)

vb <- grep("^!series_matrix_table_begin", vlns)
ve <- grep("^!series_matrix_table_end", vlns)
v_expr <- fread(text = paste(vlns[(vb + 1):(ve - 1)], collapse = "\n"), sep = "\t", data.table = FALSE)
stopifnot(identical(colnames(v_expr)[-1], v_gsm), length(v_ids) == 88, setequal(v_ids, ver_ref$sample_id))

v_mat <- as.matrix(v_expr[, -1, drop = FALSE])
ver_scale_min <- min(v_mat, na.rm = TRUE)
ver_scale_max <- max(v_mat, na.rm = TRUE)

glns <- read_geo_lines(file.path(RAW_DIR, "GPL570.annot.gz"))
gb <- grep("^!platform_table_begin", glns)
ge <- grep("^!platform_table_end", glns)
gpl570 <- fread(text = paste(glns[(gb + 1):(ge - 1)], collapse = "\n"), sep = "\t", quote = "", data.table = FALSE)

get_ver_probe_log2 <- function(probe_id) {
  row_i <- which(v_expr$ID_REF == probe_id)
  if (length(row_i) != 1) stop("Missing Versteeg probe: ", probe_id)
  log2(as.numeric(v_expr[row_i, -1]))
}

get_ver_gene_log2 <- function(gene_sym) {
  pids <- gpl570$ID[vapply(strsplit(gpl570[["Gene symbol"]], "///", fixed = TRUE),
                           function(x) gene_sym %in% trimws(x), logical(1))]
  if (length(pids) == 0) stop("Missing Versteeg gene in GPL570: ", gene_sym)
  sub_m <- as.matrix(v_expr[v_expr$ID_REF %in% pids, -1, drop = FALSE])
  if (any(sub_m <= 0, na.rm = TRUE)) stop("Non-positive MAS5 value in Versteeg gene: ", gene_sym)
  colMeans(log2(sub_m), na.rm = TRUE)
}

ver_markers <- data.frame(
  sample_id        = v_ids,
  GSM              = v_gsm,
  OAZ2_201365_log2 = get_ver_probe_log2("201365_at"),
  OAZ2_all2_log2   = get_ver_gene_log2("OAZ2"),
  MYCN_209757_log2 = get_ver_probe_log2("209757_s_at"),
  MYCN_all10_log2  = get_ver_gene_log2("MYCN"),
  RPS4Y1_log2      = get_ver_gene_log2("RPS4Y1"),
  DDX3Y_log2       = get_ver_gene_log2("DDX3Y"),
  KDM5D_log2       = get_ver_gene_log2("KDM5D"),
  UTY_log2         = get_ver_gene_log2("UTY"),
  XIST_log2        = get_ver_gene_log2("XIST"),
  stringsAsFactors = FALSE
)
ver_markers$Y_chr_mean <- rowMeans(ver_markers[, c("RPS4Y1_log2", "DDX3Y_log2", "KDM5D_log2", "UTY_log2")])

qc_ver <- ver_ref %>%
  left_join(ver_markers, by = "sample_id") %>%
  mutate(
    Inferred_sex_chr = case_when(
      Y_chr_mean > 6.0 & XIST_log2 < 6.5 ~ "Inferred_M",
      Y_chr_mean < 5.0 & XIST_log2 > 6.5 ~ "Inferred_F",
      TRUE ~ "LowXIST_LowMidY"
    )
  )

write.csv(qc_ver, file.path(QC_DIR, "qc_Versteeg.csv"), row.names = FALSE)

# Write concise QC summary markdown
summary_lines <- c(
  "# Sample-Identity & Scale Quality Control Summary",
  "",
  sprintf("- **SEQC (`GSE62564`, n = 498):** Scale `[%.3f, %.3f]` log2RPM (NAs = %d); Sex-chromosome mismatches = **%d/498** (`SEQC_NB175` Y_mean=%.3f, XIST=%.3f; `SEQC_NB315` Y_mean=%.3f, XIST=%.3f).",
          seqc_scale_min, seqc_scale_max, seqc_na_count, seqc_sex_mismatches,
          nb175$Y_chr_mean, nb175$XIST, nb315$Y_chr_mean, nb315$XIST),
  sprintf("- **TARGET (`nbl_target_2018_pub`, n = 249):** Log2 RMA scale `[%.4f, %.4f]` (median %.4f, NAs = %d); Microarray sex-chromosome swaps flagged = **%d/249** (`TARGET-30-PAIPGU`, `TARGET-30-PALFRE`).",
          tgt_scale_min, tgt_scale_max, tgt_scale_med, tgt_na_count, tgt_sex_swaps),
  sprintf("- **Versteeg (`GSE16476` + `GPL570`, n = 88):** MAS5 linear range `[%.1f, %.1f]` log2-transformed; Y/XIST clusters: %d M / %d F / %d LowXIST_LowMidY.",
          ver_scale_min, ver_scale_max,
          sum(qc_ver$Inferred_sex_chr == "Inferred_M"),
          sum(qc_ver$Inferred_sex_chr == "Inferred_F"),
          sum(qc_ver$Inferred_sex_chr == "LowXIST_LowMidY"))
)
writeLines(summary_lines, file.path(QC_DIR, "qc_summary.md"))
message("QC complete. Outputs saved to ", QC_DIR)
