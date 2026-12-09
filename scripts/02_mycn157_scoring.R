#!/usr/bin/env Rscript
# ==============================================================================
# 02_mycn157_scoring.R
# Unified Probe/Transcript-to-Gene Mapping & MYCN-157 Activity Scoring
# Outputs: data_clean/{SEQC_GSE62564,TARGET_249,Versteeg_88}_clean.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
})

options(stringsAsFactors = FALSE)

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
ensure_dirs(CLEAN_DIR, QC_DIR)

# ------------------------------------------------------------------------------
# Helper: Compute MYCN-157 unweighted, weighted, and non-MNA re-z-scored values
# ------------------------------------------------------------------------------
compute_mycn157_scores <- function(expr_mat, gene_meta, mna_vec, prefix = "MYCN157") {
  mapped_genes <- colnames(expr_mat)
  gm <- gene_meta[match(mapped_genes, gene_meta$Gene), , drop = FALSE]
  stopifnot(identical(gm$Gene, mapped_genes))

  # Standardize each gene across all samples (mean=0, sd=1, ddof=1)
  z_all <- scale(expr_mat, center = TRUE, scale = TRUE)
  valid_cols <- apply(z_all, 2, function(col) all(is.finite(col)))
  if (!all(valid_cols)) {
    warning("Dropping zero-variance/non-finite genes: ", paste(mapped_genes[!valid_cols], collapse = ", "))
    z_all <- z_all[, valid_cols, drop = FALSE]
    gm    <- gm[valid_cols, , drop = FALSE]
  }

  up_idx   <- gm$Direction == "UP"
  down_idx <- gm$Direction == "DOWN"
  stopifnot(sum(up_idx) > 0, sum(down_idx) > 0)

  unweighted <- rowMeans(z_all[, up_idx, drop = FALSE], na.rm = TRUE) -
                rowMeans(z_all[, down_idx, drop = FALSE], na.rm = TRUE)

  w_vec <- -gm$Mean_shMYCN
  denom <- sum(abs(gm$Mean_shMYCN))
  weighted <- as.numeric(z_all %*% w_vec) / denom

  nonmna_idx <- !is.na(mna_vec) & (mna_vec == 0L)
  nonmna_rez <- rep(NA_real_, nrow(expr_mat))
  if (sum(nonmna_idx) >= 3) {
    sub_mat <- expr_mat[nonmna_idx, , drop = FALSE]
    z_nm <- scale(sub_mat, center = TRUE, scale = TRUE)
    valid_nm <- apply(z_nm, 2, function(col) all(is.finite(col)))
    z_nm <- z_nm[, valid_nm, drop = FALSE]
    gm_nm <- gm[valid_nm, , drop = FALSE]
    up_nm <- gm_nm$Direction == "UP"
    dn_nm <- gm_nm$Direction == "DOWN"
    nonmna_rez[nonmna_idx] <- rowMeans(z_nm[, up_nm, drop = FALSE], na.rm = TRUE) -
                              rowMeans(z_nm[, dn_nm, drop = FALSE], na.rm = TRUE)
  }

  out <- data.frame(
    unweighted = as.numeric(unweighted),
    weighted   = as.numeric(weighted),
    nonMNA_rez = as.numeric(nonmna_rez),
    stringsAsFactors = FALSE
  )
  names(out) <- c(paste0(prefix, "_unweighted"),
                  paste0(prefix, "_weighted"),
                  paste0(prefix, "_nonMNA_rez"))
  out
}

# ------------------------------------------------------------------------------
# Load MYCN-157 signature & unified Entrez/alias crosswalk from resources/
# ------------------------------------------------------------------------------
gene_meta   <- read.csv(file.path(RES_DIR, "MYCN157_genes_with_weights.csv"), check.names = FALSE)
alias_tbl   <- read.csv(file.path(RES_DIR, "MYCN157_alias_table.csv"), check.names = FALSE)
unified_map <- read.csv(file.path(RES_DIR, "MYCN157_unified_id_mapping.csv"), check.names = FALSE)

gene_meta$shMYCN_a    <- as.numeric(gene_meta$shMYCN_a)
gene_meta$shMYCN_b    <- as.numeric(gene_meta$shMYCN_b)
gene_meta$Mean_shMYCN <- as.numeric(gene_meta$Mean_shMYCN)
stopifnot(nrow(gene_meta) == 157, nrow(unified_map) == 157)

tgt_dir <- file.path(RAW_DIR, "nbl_target_2018_pub", "nbl_target_2018_pub")
t_expr  <- fread(file.path(tgt_dir, "data_mrna_agilent_microarray.txt"), data.table = FALSE)

# RefSeq annotation derived cleanly from unified_map for SEQC GSE62564
seqc_ref_ok <- unified_map[!is.na(unified_map$SEQC_Mapped) & unified_map$SEQC_Mapped, , drop = FALSE]
seqc_annot <- data.frame(
  Gene   = seqc_ref_ok$Original_Symbol_Valentijn2012,
  Entrez = as.character(seqc_ref_ok$Entrez_Gene_Id),
  RefSeq = seqc_ref_ok$SEQC_RefSeq_IDs,
  Symbol = seqc_ref_ok$SEQC_Symbol,
  Method = seqc_ref_ok$SEQC_Match_Method,
  stringsAsFactors = FALSE
)

manual_aliases <- list(TMEM150C = c("FLJ12993"), RAGE = c("MOK"))
manual_entrez  <- list(RAGE = "5891", TMEM150C = "441027")

build_gene_lookup <- function(g) {
  aliases <- character(0)
  entrez  <- character(0)
  ka <- alias_tbl[alias_tbl$Gene == g, , drop = FALSE]
  if (nrow(ka) > 0) {
    aliases <- c(aliases, ka$Candidate_alias, ka$Resolved_annotated_symbol)
    if (!is.na(ka$EntrezGeneID) && nzchar(ka$EntrezGeneID)) {
      entrez <- c(entrez, as.character(as.integer(ka$EntrezGeneID)))
    }
  }
  if (g %in% names(manual_aliases)) aliases <- c(aliases, manual_aliases[[g]])
  if (g %in% names(manual_entrez))  entrez  <- c(entrez, manual_entrez[[g]])

  u_e <- unified_map$Entrez_Gene_Id[unified_map$Original_Symbol_Valentijn2012 == g]
  if (length(u_e) > 0) entrez <- c(entrez, as.character(na.omit(u_e)))

  t_e <- t_expr$Entrez_Gene_Id[t_expr$Hugo_Symbol == g]
  if (length(t_e) > 0) entrez <- c(entrez, as.character(na.omit(t_e)))

  aliases <- setdiff(unique(trimws(aliases[!is.na(aliases) & nzchar(aliases)])), g)
  entrez  <- unique(trimws(entrez[!is.na(entrez) & nzchar(entrez) & entrez != "NA"]))
  list(aliases = aliases, entrez = entrez)
}
lookup_list <- setNames(lapply(gene_meta$Gene, build_gene_lookup), gene_meta$Gene)

# ==============================================================================
# 1. SEQC (GSE62564)
# ==============================================================================
message("[1/3] Scoring SEQC (GSE62564)...")

seqc_expr <- fread(file.path(RAW_DIR, "GSE62564_SEQC_NB_RNA-Seq_log2RPM.txt.gz"), data.table = FALSE)
qc_seqc   <- read.csv(file.path(QC_DIR, "qc_SEQC.csv"), check.names = FALSE)
seqc_ids  <- qc_seqc$SEQC_ID
stopifnot(nrow(qc_seqc) == 498, all(seqc_ids %in% colnames(seqc_expr)[-1]))

seqc_map_rows <- vector("list", nrow(gene_meta))
seqc_gene_mat <- matrix(NA_real_, nrow = length(seqc_ids), ncol = nrow(gene_meta),
                        dimnames = list(seqc_ids, gene_meta$Gene))
seqc_keep <- logical(nrow(gene_meta))

for (i in seq_len(nrow(gene_meta))) {
  g <- gene_meta$Gene[i]
  hit <- seqc_annot[seqc_annot$Gene == g, , drop = FALSE]
  rs_hit <- character(0)
  if (nrow(hit) > 0) {
    rs_vec <- sub("\\.[0-9]+$", "", trimws(unlist(strsplit(hit$RefSeq, "[;,]"))))
    rs_hit <- intersect(unique(rs_vec), seqc_expr$RefSeqID)
  }

  if (length(rs_hit) > 0) {
    sub_m <- as.matrix(seqc_expr[seqc_expr$RefSeqID %in% rs_hit, seqc_ids, drop = FALSE])
    seqc_gene_mat[, i] <- colMeans(sub_m, na.rm = TRUE)
    seqc_keep[i] <- TRUE
    seqc_map_rows[[i]] <- data.frame(
      Gene = g, Direction = gene_meta$Direction[i], Mean_shMYCN = gene_meta$Mean_shMYCN[i],
      Mapped = TRUE, Match_Method = hit$Method[1], Matched_Symbol = hit$Symbol[1],
      Entrez_Gene_Id = hit$Entrez[1], N_Transcripts_Or_Probes = length(rs_hit),
      Matched_IDs = paste(rs_hit, collapse = ";"), stringsAsFactors = FALSE
    )
  } else {
    lk <- lookup_list[[g]]
    seqc_map_rows[[i]] <- data.frame(
      Gene = g, Direction = gene_meta$Direction[i], Mean_shMYCN = gene_meta$Mean_shMYCN[i],
      Mapped = FALSE, Match_Method = "unmapped", Matched_Symbol = NA_character_,
      Entrez_Gene_Id = paste(lk$entrez, collapse = ";"), N_Transcripts_Or_Probes = 0L,
      Matched_IDs = NA_character_, stringsAsFactors = FALSE
    )
  }
}

seqc_map_df <- bind_rows(seqc_map_rows)
write.csv(seqc_map_df, file.path(QC_DIR, "gene_mapping_SEQC.csv"), row.names = FALSE)

seqc_scores <- compute_mycn157_scores(seqc_gene_mat[, seqc_keep, drop = FALSE],
                                      gene_meta, qc_seqc$MYCN_status, prefix = "MYCN157")

SEQC_clean <- data.frame(
  sample_id               = qc_seqc$SEQC_ID,
  cohort                  = "SEQC",
  GSE62564_GSM_reanalysis = qc_seqc$GSE62564_GSM_reanalysis,
  Sex                     = qc_seqc$Sex_GSE62564,
  OAZ2                    = qc_seqc$OAZ2_62564,
  MYCN                    = qc_seqc$MYCN_62564,
  MYCN157_unweighted      = seqc_scores$MYCN157_unweighted,
  MYCN157_weighted        = seqc_scores$MYCN157_weighted,
  MYCN157_nonMNA_rez      = seqc_scores$MYCN157_nonMNA_rez,
  MNA                     = as.integer(qc_seqc$MYCN_status),
  OS_days                 = as.numeric(qc_seqc$OS_day_GSE62564),
  OS_event                = as.integer(qc_seqc$OS_event_GSE62564),
  EFS_days                = as.numeric(qc_seqc$EFS_day_GSE62564),
  EFS_event               = as.integer(qc_seqc$EFS_event_GSE62564),
  Death_from_disease      = as.integer(qc_seqc$Death_from_disease),
  Age_days                = as.numeric(qc_seqc$Age_days_GSE62564),
  Age_continuous          = as.numeric(qc_seqc$Age_days_GSE62564) / 365.25,
  Age18                   = as.integer(qc_seqc$Age_days_GSE62564 >= 547.5),
  Age_std                 = as.integer(qc_seqc$Age_days_GSE62564 >= 547.5),
  INSS_stage              = as.character(qc_seqc$INSS_stage),
  Stage4                  = as.integer(qc_seqc$Stage4),
  COG_risk_group          = ifelse(qc_seqc$HighRisk_GSE62564 == "HR", "high_risk", "non_high_risk"),
  stringsAsFactors        = FALSE
)
write.csv(SEQC_clean, file.path(CLEAN_DIR, "SEQC_GSE62564_clean.csv"), row.names = FALSE)

# ==============================================================================
# 2. TARGET (nbl_target_2018_pub)
# ==============================================================================
message("[2/3] Scoring TARGET (nbl_target_2018_pub)...")

qc_tgt <- read.csv(file.path(QC_DIR, "qc_TARGET.csv"), check.names = FALSE)
tgt_cols <- paste0(qc_tgt$sample_id, "-01")
stopifnot(nrow(qc_tgt) == 249, all(tgt_cols %in% colnames(t_expr)))

tgt_map_rows <- vector("list", nrow(gene_meta))
tgt_gene_mat <- matrix(NA_real_, nrow = nrow(qc_tgt), ncol = nrow(gene_meta),
                       dimnames = list(qc_tgt$sample_id, gene_meta$Gene))
tgt_keep <- logical(nrow(gene_meta))
t_entrez_chr <- as.character(t_expr$Entrez_Gene_Id)

for (i in seq_len(nrow(gene_meta))) {
  g  <- gene_meta$Gene[i]
  lk <- lookup_list[[g]]

  hit_rows <- which(t_expr$Hugo_Symbol == g)
  method   <- "exact_symbol"
  matched_sym <- g

  if (length(hit_rows) == 0 && length(lk$aliases) > 0) {
    hit_rows <- which(t_expr$Hugo_Symbol %in% lk$aliases)
    if (length(hit_rows) > 0) {
      method <- "hgnc_alias"
      matched_sym <- paste(unique(t_expr$Hugo_Symbol[hit_rows]), collapse = ";")
    }
  }
  if (length(hit_rows) == 0 && length(lk$entrez) > 0) {
    hit_rows <- which(!is.na(t_entrez_chr) & t_entrez_chr %in% lk$entrez)
    if (length(hit_rows) > 0) {
      method <- "entrez_id"
      matched_sym <- paste(unique(t_expr$Hugo_Symbol[hit_rows]), collapse = ";")
    }
  }

  if (length(hit_rows) > 0) {
    sub_m <- as.matrix(t_expr[hit_rows, tgt_cols, drop = FALSE])
    tgt_gene_mat[, i] <- colMeans(sub_m, na.rm = TRUE)
    tgt_keep[i] <- TRUE
    tgt_map_rows[[i]] <- data.frame(
      Gene = g, Direction = gene_meta$Direction[i], Mean_shMYCN = gene_meta$Mean_shMYCN[i],
      Mapped = TRUE, Match_Method = method, Matched_Symbol = matched_sym,
      Entrez_Gene_Id = paste(unique(t_entrez_chr[hit_rows]), collapse = ";"),
      N_Transcripts_Or_Probes = length(hit_rows),
      Matched_IDs = paste(t_expr$Hugo_Symbol[hit_rows], collapse = ";"),
      stringsAsFactors = FALSE
    )
  } else {
    tgt_map_rows[[i]] <- data.frame(
      Gene = g, Direction = gene_meta$Direction[i], Mean_shMYCN = gene_meta$Mean_shMYCN[i],
      Mapped = FALSE, Match_Method = "unmapped", Matched_Symbol = NA_character_,
      Entrez_Gene_Id = paste(lk$entrez, collapse = ";"),
      N_Transcripts_Or_Probes = 0L, Matched_IDs = NA_character_,
      stringsAsFactors = FALSE
    )
  }
}

tgt_map_df <- bind_rows(tgt_map_rows)
write.csv(tgt_map_df, file.path(QC_DIR, "gene_mapping_TARGET.csv"), row.names = FALSE)

tgt_mna <- ifelse(qc_tgt$MYCN_status == "Amplified", 1L,
                  ifelse(qc_tgt$MYCN_status == "Non-amplified", 0L, NA_integer_))
tgt_scores <- compute_mycn157_scores(tgt_gene_mat[, tgt_keep, drop = FALSE],
                                     gene_meta, tgt_mna, prefix = "MYCN157")

TARGET_clean <- data.frame(
  sample_id          = qc_tgt$sample_id,
  cohort             = "TARGET",
  cBio_SAMPLE_ID     = qc_tgt$SAMPLE_ID,
  Sex                = qc_tgt$SEX,
  QC_sex_mismatch    = as.logical(qc_tgt$Sex_swap_flag),
  OAZ2               = qc_tgt$OAZ2_cBio,
  MYCN               = qc_tgt$MYCN_cBio,
  MYCN157_unweighted = tgt_scores$MYCN157_unweighted,
  MYCN157_weighted   = tgt_scores$MYCN157_weighted,
  MYCN157_nonMNA_rez = tgt_scores$MYCN157_nonMNA_rez,
  MNA                = tgt_mna,
  OS_days            = as.numeric(qc_tgt$OS_days),
  OS_event           = as.integer(qc_tgt$OS_event),
  EFS_days           = as.numeric(qc_tgt$EFS_TIME_num),
  EFS_event          = as.integer(qc_tgt$EFS_event_cbio),
  Age_days           = as.numeric(qc_tgt$age_at_diagnosis_days),
  Age_continuous     = as.numeric(qc_tgt$age_at_diagnosis_days) / 365.25,
  Age18              = as.integer(qc_tgt$age_at_diagnosis_days >= 547.5),
  Age_std            = as.integer(qc_tgt$age_at_diagnosis_days >= 547.5),
  INSS_stage         = as.character(qc_tgt$INSS_stage),
  Stage4             = ifelse(qc_tgt$INSS_stage == "unknown" | is.na(qc_tgt$INSS_stage),
                              NA_integer_, as.integer(qc_tgt$INSS_stage == "stage_4")),
  COG_risk_group     = ifelse(qc_tgt$COG_risk_group == "unknown", NA_character_, as.character(qc_tgt$COG_risk_group)),
  stringsAsFactors   = FALSE
)
write.csv(TARGET_clean, file.path(CLEAN_DIR, "TARGET_249_clean.csv"), row.names = FALSE)

# ==============================================================================
# 3. VERSTEEG (GSE16476 + GPL570)
# ==============================================================================
message("[3/3] Scoring Versteeg (GSE16476 + GPL570)...")

qc_ver <- read.csv(file.path(QC_DIR, "qc_Versteeg.csv"), check.names = FALSE)
stopifnot(nrow(qc_ver) == 88)

con <- gzfile(file.path(RAW_DIR, "GSE16476_series_matrix.txt.gz"), "rt")
vlns <- readLines(con, warn = FALSE); close(con)
vb <- grep("^!series_matrix_table_begin", vlns)
ve <- grep("^!series_matrix_table_end", vlns)
v_expr <- fread(text = paste(vlns[(vb + 1):(ve - 1)], collapse = "\n"), sep = "\t", data.table = FALSE)

con <- gzfile(file.path(RAW_DIR, "GPL570.annot.gz"), "rt")
glns <- readLines(con, warn = FALSE); close(con)
gb <- grep("^!platform_table_begin", glns)
ge <- grep("^!platform_table_end", glns)
gpl570 <- fread(text = paste(glns[(gb + 1):(ge - 1)], collapse = "\n"), sep = "\t", quote = "", data.table = FALSE)

gpl_sym_tokens <- lapply(strsplit(as.character(gpl570[["Gene symbol"]]), "///", fixed = TRUE), trimws)
gpl_ent_tokens <- lapply(strsplit(as.character(gpl570[["Gene ID"]]), "///", fixed = TRUE), trimws)
ver_gsms <- qc_ver$GSM

ver_map_rows <- vector("list", nrow(gene_meta))
ver_gene_mean_mat <- matrix(NA_real_, nrow = nrow(qc_ver), ncol = nrow(gene_meta),
                            dimnames = list(qc_ver$sample_id, gene_meta$Gene))
ver_gene_maxm_mat <- matrix(NA_real_, nrow = nrow(qc_ver), ncol = nrow(gene_meta),
                            dimnames = list(qc_ver$sample_id, gene_meta$Gene))
ver_keep <- logical(nrow(gene_meta))

for (i in seq_len(nrow(gene_meta))) {
  g  <- gene_meta$Gene[i]
  lk <- lookup_list[[g]]

  hit_idx <- which(vapply(gpl_sym_tokens, function(x) g %in% x, logical(1)))
  method  <- "exact_symbol"

  if (length(hit_idx) == 0 && length(lk$aliases) > 0) {
    hit_idx <- which(vapply(gpl_sym_tokens, function(x) any(x %in% lk$aliases), logical(1)))
    if (length(hit_idx) > 0) method <- "hgnc_alias"
  }
  if (length(hit_idx) == 0 && length(lk$entrez) > 0) {
    hit_idx <- which(vapply(gpl_ent_tokens, function(x) any(x %in% lk$entrez), logical(1)))
    if (length(hit_idx) > 0) method <- "entrez_id"
  }

  if (length(hit_idx) > 0) {
    pids <- gpl570$ID[hit_idx]
    expr_rows <- match(pids, v_expr$ID_REF)
    raw_m <- as.matrix(v_expr[expr_rows, ver_gsms, drop = FALSE])
    if (any(is.na(raw_m)) || any(raw_m <= 0)) stop("Non-positive MAS5 value in: ", g)

    # Log2-transform BEFORE multi-probe averaging
    log2_m <- log2(raw_m)
    ver_gene_mean_mat[, i] <- colMeans(log2_m, na.rm = TRUE)
    best_idx <- which.max(rowMeans(log2_m, na.rm = TRUE))
    ver_gene_maxm_mat[, i] <- as.numeric(log2_m[best_idx, ])

    ver_keep[i] <- TRUE
    ver_map_rows[[i]] <- data.frame(
      Gene = g, Direction = gene_meta$Direction[i], Mean_shMYCN = gene_meta$Mean_shMYCN[i],
      Mapped = TRUE, Match_Method = method,
      Matched_Symbol = paste(unique(gpl570[["Gene symbol"]][hit_idx]), collapse = ";"),
      Entrez_Gene_Id = paste(unique(gpl570[["Gene ID"]][hit_idx]), collapse = ";"),
      N_Transcripts_Or_Probes = length(pids),
      Matched_IDs = paste(pids, collapse = ";"),
      MaxMean_Probe_ID = pids[best_idx],
      stringsAsFactors = FALSE
    )
  } else {
    ver_map_rows[[i]] <- data.frame(
      Gene = g, Direction = gene_meta$Direction[i], Mean_shMYCN = gene_meta$Mean_shMYCN[i],
      Mapped = FALSE, Match_Method = "unmapped", Matched_Symbol = NA_character_,
      Entrez_Gene_Id = paste(lk$entrez, collapse = ";"),
      N_Transcripts_Or_Probes = 0L, Matched_IDs = NA_character_,
      MaxMean_Probe_ID = NA_character_,
      stringsAsFactors = FALSE
    )
  }
}

ver_map_df <- bind_rows(ver_map_rows)
write.csv(ver_map_df, file.path(QC_DIR, "gene_mapping_Versteeg.csv"), row.names = FALSE)

ver_scores_mean <- compute_mycn157_scores(ver_gene_mean_mat[, ver_keep, drop = FALSE],
                                          gene_meta, qc_ver$mycn_amp, prefix = "MYCN157")
ver_scores_maxm <- compute_mycn157_scores(ver_gene_maxm_mat[, ver_keep, drop = FALSE],
                                          gene_meta, qc_ver$mycn_amp, prefix = "MYCN157_maxmean")

Versteeg_clean <- data.frame(
  sample_id                    = qc_ver$sample_id,
  cohort                       = "Versteeg",
  GSM                          = qc_ver$GSM,
  OAZ2                         = qc_ver$OAZ2_201365_log2,
  MYCN                         = qc_ver$MYCN_209757_log2,
  MYCN157_unweighted           = ver_scores_mean$MYCN157_unweighted,
  MYCN157_weighted             = ver_scores_mean$MYCN157_weighted,
  MYCN157_nonMNA_rez           = ver_scores_mean$MYCN157_nonMNA_rez,
  MYCN157_maxmean_probe        = ver_scores_maxm$MYCN157_maxmean_unweighted,
  MYCN157_weighted_maxmean     = ver_scores_maxm$MYCN157_maxmean_weighted,
  MYCN157_nonMNA_rez_maxmean   = ver_scores_maxm$MYCN157_maxmean_nonMNA_rez,
  MNA                          = as.integer(qc_ver$mycn_amp),
  OS_days                      = as.numeric(qc_ver$OS_days),
  OS_event                     = as.integer(qc_ver$all_cause_death_derived),
  OS_event_R2_NTI              = as.integer(qc_ver$OS_event_R2_NTI),
  death_cause                  = as.character(qc_ver$death_cause),
  Age_continuous               = as.numeric(qc_ver$age_year),
  Age18                        = NA_integer_,
  Age_gt_1y                    = as.integer(qc_ver$agegroup == ">1"),
  Age_std                      = as.integer(qc_ver$agegroup == ">1"),
  INSS_stage                   = as.character(qc_ver$INSS),
  Stage4                       = as.integer(qc_ver$INSS == "st4"),
  COG_risk_group               = NA_character_,
  OAZ2_all2_log2               = qc_ver$OAZ2_all2_log2,
  MYCN_all10_log2              = qc_ver$MYCN_all10_log2,
  stringsAsFactors             = FALSE
)
write.csv(Versteeg_clean, file.path(CLEAN_DIR, "Versteeg_88_clean.csv"), row.names = FALSE)
message("MYCN-157 scoring & clean datasets written to ", CLEAN_DIR)
