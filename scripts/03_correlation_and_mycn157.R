#!/usr/bin/env Rscript
# 03_correlation_and_mycn157.R
# Cohort Characteristics, OAZ2-MYCN mRNA Correlation, and MYCN-157 Partial Correlation

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(survival)
  library(ppcor)
})

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths & Input Verification
# ------------------------------------------------------------------------------
source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
ensure_dirs(TAB_DIR)
clean_dir <- CLEAN_DIR
qc_dir    <- QC_DIR
tab_dir   <- TAB_DIR

seqc <- fread(file.path(clean_dir, "SEQC_GSE62564_clean.csv"), data.table = FALSE)
targ <- fread(file.path(clean_dir, "TARGET_249_clean.csv"), data.table = FALSE)
vers <- fread(file.path(clean_dir, "Versteeg_88_clean.csv"), data.table = FALSE)

map_seqc <- fread(file.path(qc_dir, "gene_mapping_SEQC.csv"), data.table = FALSE)
map_targ <- fread(file.path(qc_dir, "gene_mapping_TARGET.csv"), data.table = FALSE)
map_vers <- fread(file.path(qc_dir, "gene_mapping_Versteeg.csv"), data.table = FALSE)

format_mapping_summary <- function(mp) {
  n_tot <- nrow(mp)
  n_map <- sum(mp$Mapped == TRUE, na.rm = TRUE)
  up_tot <- sum(mp$Direction == "UP", na.rm = TRUE)
  up_map <- sum(mp$Mapped == TRUE & mp$Direction == "UP", na.rm = TRUE)
  dn_tot <- sum(mp$Direction == "DOWN", na.rm = TRUE)
  dn_map <- sum(mp$Mapped == TRUE & mp$Direction == "DOWN", na.rm = TRUE)
  sprintf("%d/%d (UP %d/%d, DOWN %d/%d)", n_map, n_tot, up_map, up_tot, dn_map, dn_tot)
}

# ------------------------------------------------------------------------------
# 1. Helper Functions (Standard Library Based)
# ------------------------------------------------------------------------------
fisher_z_ci <- function(r, n, z_crit = 1.959964) {
  if (is.na(r) || n <= 3 || abs(r) >= 1) {
    return(c(low = NA_real_, high = NA_real_))
  }
  z <- atanh(r)
  se <- 1 / sqrt(n - 3)
  c(low = tanh(z - z_crit * se), high = tanh(z + z_crit * se))
}

boot_cor_stats <- function(x, y, method = "pearson", B = 4000L, seed = 20261124L) {
  ok <- stats::complete.cases(x, y)
  x <- x[ok]
  y <- y[ok]
  n <- length(x)
  set.seed(seed)
  boot_vals <- replicate(B, {
    idx <- sample.int(n, size = n, replace = TRUE)
    suppressWarnings(stats::cor(x[idx], y[idx], method = method))
  })
  boot_vals <- boot_vals[is.finite(boot_vals)]
  qs <- stats::quantile(boot_vals, probs = c(0.025, 0.975), names = FALSE)
  list(
    se = stats::sd(boot_vals),
    ci_low = qs[1],
    ci_high = qs[2],
    n_valid_boot = length(boot_vals)
  )
}

boot_pcor_spearman_stats <- function(x, y, z, B = 4000L, seed = 20261124L) {
  ok <- stats::complete.cases(x, y, z)
  x <- x[ok]
  y <- y[ok]
  z <- z[ok]
  n <- length(x)
  set.seed(seed)
  boot_vals <- replicate(B, {
    idx <- sample.int(n, size = n, replace = TRUE)
    res <- tryCatch(
      suppressWarnings(ppcor::pcor.test(x[idx], y[idx], z[idx], method = "spearman")$estimate),
      error = function(e) NA_real_
    )
    as.numeric(res)
  })
  boot_vals <- boot_vals[is.finite(boot_vals)]
  qs <- stats::quantile(boot_vals, probs = c(0.025, 0.975), names = FALSE)
  list(
    se = stats::sd(boot_vals),
    ci_low = qs[1],
    ci_high = qs[2],
    n_valid_boot = length(boot_vals)
  )
}

calc_bivariate_cor <- function(df, cohort_label, subgroup_label, x_col, y_col,
                               include_mna_adj = FALSE, B = 4000L, seed = 20261124L) {
  sub <- df[stats::complete.cases(df[[x_col]], df[[y_col]]), , drop = FALSE]
  x <- sub[[x_col]]
  y <- sub[[y_col]]
  n <- length(x)

  pt <- stats::cor.test(x, y, method = "pearson")
  r_est <- unname(pt$estimate)
  r_ci <- fisher_z_ci(r_est, n)
  b_res <- boot_cor_stats(x, y, method = "pearson", B = B, seed = seed)

  st <- suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = FALSE))
  rho_est <- unname(st$estimate)

  mna_adj_n <- NA_integer_
  mna_adj_pearson_r <- NA_real_
  mna_adj_pearson_p <- NA_real_
  mna_adj_spearman_rho <- NA_real_
  mna_adj_spearman_p <- NA_real_

  if (include_mna_adj) {
    sub_mna <- sub[!is.na(sub$MNA), , drop = FALSE]
    mna_adj_n <- nrow(sub_mna)
    pc_p <- ppcor::pcor.test(sub_mna[[x_col]], sub_mna[[y_col]], sub_mna$MNA, method = "pearson")
    pc_s <- suppressWarnings(ppcor::pcor.test(sub_mna[[x_col]], sub_mna[[y_col]], sub_mna$MNA, method = "spearman"))
    mna_adj_pearson_r <- as.numeric(pc_p$estimate)
    mna_adj_pearson_p <- as.numeric(pc_p$p.value)
    mna_adj_spearman_rho <- as.numeric(pc_s$estimate)
    mna_adj_spearman_p <- as.numeric(pc_s$p.value)
  }

  data.frame(
    cohort = cohort_label,
    subgroup = subgroup_label,
    x_var = x_col,
    y_var = y_col,
    n = n,
    pearson_r = r_est,
    pearson_ci_low_fisherz = unname(r_ci["low"]),
    pearson_ci_high_fisherz = unname(r_ci["high"]),
    pearson_p = pt$p.value,
    boot_se_pearson = b_res$se,
    boot_ci_low_pearson = b_res$ci_low,
    boot_ci_high_pearson = b_res$ci_high,
    spearman_rho = rho_est,
    spearman_p = st$p.value,
    mna_adj_n = mna_adj_n,
    mna_adj_pearson_r = mna_adj_pearson_r,
    mna_adj_pearson_p = mna_adj_pearson_p,
    mna_adj_spearman_rho = mna_adj_spearman_rho,
    mna_adj_spearman_p = mna_adj_spearman_p,
    stringsAsFactors = FALSE
  )
}

calc_mycn157_cor <- function(df, cohort_label, subgroup_label,
                             oaz2_col, mycn_col, sig_col,
                             n_genes_mapped, sensitivity_label = NA_character_,
                             B = 4000L, seed = 20261124L) {
  sub <- df[stats::complete.cases(df[[oaz2_col]], df[[mycn_col]], df[[sig_col]]), , drop = FALSE]
  x <- sub[[oaz2_col]]
  y <- sub[[sig_col]]
  z <- sub[[mycn_col]]
  n <- nrow(sub)

  st <- suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = FALSE))
  rho_est <- unname(st$estimate)
  fz_ci <- fisher_z_ci(rho_est, n)
  b_ord <- boot_cor_stats(x, y, method = "spearman", B = B, seed = seed)

  pc <- suppressWarnings(ppcor::pcor.test(x, y, z, method = "spearman"))
  b_part <- boot_pcor_spearman_stats(x, y, z, B = B, seed = seed)

  out <- data.frame(
    cohort = cohort_label,
    subgroup = subgroup_label,
    oaz2_var = oaz2_col,
    mycn_var = mycn_col,
    mycn157_var = sig_col,
    n = n,
    n_genes_mapped = n_genes_mapped,
    spearman_rho = rho_est,
    spearman_ci_low_fisherz = unname(fz_ci["low"]),
    spearman_ci_high_fisherz = unname(fz_ci["high"]),
    boot_se_spearman = b_ord$se,
    boot_ci_low_spearman = b_ord$ci_low,
    boot_ci_high_spearman = b_ord$ci_high,
    spearman_p = st$p.value,
    partial_spearman_rho = as.numeric(pc$estimate),
    partial_spearman_stat = as.numeric(pc$statistic),
    partial_spearman_p = as.numeric(pc$p.value),
    boot_se_partial_spearman = b_part$se,
    boot_ci_low_partial_spearman = b_part$ci_low,
    boot_ci_high_partial_spearman = b_part$ci_high,
    stringsAsFactors = FALSE
  )
  if (!is.na(sensitivity_label)) {
    out$sensitivity_analysis <- sensitivity_label
    out <- out[, c("sensitivity_analysis", setdiff(names(out), "sensitivity_analysis"))]
  }
  out
}

# ------------------------------------------------------------------------------
# 2. Table 1: Cohort Characteristics
# ------------------------------------------------------------------------------
summarize_cohort_table1 <- function(df, cohort_name, cohort_role, accession, platform,
                                    age_cutoff_col, age_cutoff_def,
                                    mapped_summary, qc_note) {
  n_total <- nrow(df)
  os_df <- df[!is.na(df$OS_days) & !is.na(df$OS_event), , drop = FALSE]
  n_os_nonmissing <- nrow(os_df)
  os_events <- sum(os_df$OS_event == 1L)
  os_event_pct <- round(100 * os_events / n_os_nonmissing, 1)

  # Reverse Kaplan-Meier for median follow-up
  rev_km <- survival::survfit(survival::Surv(OS_days, 1L - OS_event) ~ 1, data = os_df)
  rev_tab <- summary(rev_km)$table
  med_fu_days <- as.numeric(rev_tab["median"])
  med_fu_lcl_days <- as.numeric(rev_tab["0.95LCL"])
  med_fu_ucl_days <- as.numeric(rev_tab["0.95UCL"])
  med_fu_years <- round(med_fu_days / 365.25, 2)

  # Simple median follow-up among censored patients (OS_event == 0)
  cens_days <- os_df$OS_days[os_df$OS_event == 0L]
  cens_med_days <- if (length(cens_days) > 0) stats::median(cens_days) else NA_real_
  cens_med_years <- round(cens_med_days / 365.25, 2)

  mna_cnt <- sum(df$MNA == 1L, na.rm = TRUE)
  nonmna_cnt <- sum(df$MNA == 0L, na.rm = TRUE)
  mna_miss <- sum(is.na(df$MNA))
  mna_pct <- round(100 * mna_cnt / (mna_cnt + nonmna_cnt), 1)

  age_vals <- df$Age_continuous[!is.na(df$Age_continuous)]
  age_med <- round(stats::median(age_vals), 2)
  age_q25 <- round(stats::quantile(age_vals, 0.25, names = FALSE), 2)
  age_q75 <- round(stats::quantile(age_vals, 0.75, names = FALSE), 2)
  age_iqr <- round(age_q75 - age_q25, 2)

  age_hi_vec <- df[[age_cutoff_col]]
  age_hi_cnt <- sum(age_hi_vec == 1L, na.rm = TRUE)
  age_hi_known <- sum(!is.na(age_hi_vec))
  age_hi_miss <- sum(is.na(age_hi_vec))
  age_hi_pct <- round(100 * age_hi_cnt / age_hi_known, 1)

  st4_cnt <- sum(df$Stage4 == 1L, na.rm = TRUE)
  st4_known <- sum(!is.na(df$Stage4))
  st4_miss <- sum(is.na(df$Stage4))
  st4_pct <- round(100 * st4_cnt / st4_known, 1)

  cog_known <- sum(!is.na(df$COG_risk_group))
  if (cog_known > 0) {
    cog_hr_cnt <- sum(df$COG_risk_group == "high_risk", na.rm = TRUE)
    cog_hr_pct <- round(100 * cog_hr_cnt / cog_known, 1)
    cog_miss <- sum(is.na(df$COG_risk_group))
  } else {
    cog_hr_cnt <- NA_integer_
    cog_hr_pct <- NA_real_
    cog_miss <- n_total
  }

  data.frame(
    cohort = cohort_name,
    cohort_role = cohort_role,
    dataset_accession = accession,
    platform = platform,
    primary_endpoint = "Strict all-cause OS",
    n_total = n_total,
    n_OS_nonmissing = n_os_nonmissing,
    OS_events = os_events,
    OS_event_pct = os_event_pct,
    median_followup_revKM_days = med_fu_days,
    median_followup_revKM_95CI_low_days = med_fu_lcl_days,
    median_followup_revKM_95CI_high_days = med_fu_ucl_days,
    median_followup_revKM_years = med_fu_years,
    median_followup_censored_days = cens_med_days,
    median_followup_censored_years = cens_med_years,
    MNA_count = mna_cnt,
    nonMNA_count = nonmna_cnt,
    MNA_missing = mna_miss,
    MNA_pct_known = mna_pct,
    age_median_years = age_med,
    age_q25_years = age_q25,
    age_q75_years = age_q75,
    age_iqr_years = age_iqr,
    age_cutoff_definition = age_cutoff_def,
    age_high_count = age_hi_cnt,
    age_high_pct_known = age_hi_pct,
    age_cutoff_missing = age_hi_miss,
    Stage4_count = st4_cnt,
    Stage4_pct_known = st4_pct,
    Stage4_missing = st4_miss,
    COG_high_risk_count = cog_hr_cnt,
    COG_high_risk_pct_known = cog_hr_pct,
    COG_risk_missing = cog_miss,
    MYCN157_mapped_genes = mapped_summary,
    qc_note = qc_note,
    excluded_duplicate_cohorts_note = paste0(
      "Excluded German Cologne overlapping cohorts: Kocak-649 (GSE45547) and ",
      "Oberthuer-251 (E-TABM-38) to avoid patient duplication with SEQC (GSE62564)."
    ),
    stringsAsFactors = FALSE
  )
}

targ_clean <- targ[!targ$QC_sex_mismatch, , drop = FALSE]

table1 <- bind_rows(
  summarize_cohort_table1(
    df = seqc,
    cohort_name = "SEQC",
    cohort_role = "Discovery (Primary)",
    accession = "GSE62564",
    platform = "Illumina HiSeq 2000 RNA-Seq (log2RPM, single platform GSE62564)",
    age_cutoff_col = "Age18",
    age_cutoff_def = ">=18 months (>=548 days)",
    mapped_summary = format_mapping_summary(map_seqc),
    qc_note = "0 sex mismatches; legacy GSE49710/49711 NB175/NB315 swap resolved by unified GSE62564 RNA-Seq."
  ),
  summarize_cohort_table1(
    df = targ,
    cohort_name = "TARGET",
    cohort_role = "External Validation 1 (Primary)",
    accession = "nbl_target_2018_pub",
    platform = "Affymetrix Human Exon 1.0 ST v2 (cBioPortal log2 RMA)",
    age_cutoff_col = "Age18",
    age_cutoff_def = ">=18 months (>=548 days)",
    mapped_summary = format_mapping_summary(map_targ),
    qc_note = "n=249 published; 2 sex-mismatch rows flagged (TARGET-30-PAIPGU, TARGET-30-PALFRE), yielding QC-clean n=247 sensitivity; EFS available (n=247, 135 events)."
  ),
  summarize_cohort_table1(
    df = targ_clean,
    cohort_name = "TARGET_QCclean",
    cohort_role = "External Validation 1 (QC-clean Sensitivity)",
    accession = "nbl_target_2018_pub (QC_sex_mismatch==FALSE)",
    platform = "Affymetrix Human Exon 1.0 ST v2 (cBioPortal log2 RMA)",
    age_cutoff_col = "Age18",
    age_cutoff_def = ">=18 months (>=548 days)",
    mapped_summary = format_mapping_summary(map_targ),
    qc_note = "Excludes 2 sex-discordant non-MNA high-risk samples (TARGET-30-PAIPGU, TARGET-30-PALFRE) from n=249."
  ),
  summarize_cohort_table1(
    df = vers,
    cohort_name = "Versteeg",
    cohort_role = "External Validation 2 (Primary)",
    accession = "GSE16476 (GPL570)",
    platform = "Affymetrix HG-U133 Plus 2.0 (MAS5 linear->log2)",
    age_cutoff_col = "Age_gt_1y",
    age_cutoff_def = ">1 year (Age18 unavailable; integer year resolution)",
    mapped_summary = format_mapping_summary(map_vers),
    qc_note = "Strict all-cause OS=33 events (30 tumor + 3 toxic; R2 NTI sensitivity=30 events); COG risk unavailable."
  )
)

write.csv(table1, file.path(tab_dir, "Table1_cohort_characteristics.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Table 2: OAZ2 vs MYCN mRNA Correlation
# ------------------------------------------------------------------------------
run_cohort_table2 <- function(df, cohort_label, include_mna = TRUE) {
  rows <- list()
  rows[[length(rows) + 1L]] <- calc_bivariate_cor(
    df, cohort_label, "Overall", "OAZ2", "MYCN", include_mna_adj = TRUE
  )
  rows[[length(rows) + 1L]] <- calc_bivariate_cor(
    df[!is.na(df$MNA) & df$MNA == 0L, , drop = FALSE],
    cohort_label, "non-MNA", "OAZ2", "MYCN", include_mna_adj = FALSE
  )
  if (include_mna) {
    rows[[length(rows) + 1L]] <- calc_bivariate_cor(
      df[!is.na(df$MNA) & df$MNA == 1L, , drop = FALSE],
      cohort_label, "MNA", "OAZ2", "MYCN", include_mna_adj = FALSE
    )
  }
  bind_rows(rows)
}

table2 <- bind_rows(
  run_cohort_table2(seqc, "SEQC", include_mna = TRUE),
  run_cohort_table2(targ, "TARGET", include_mna = TRUE),
  run_cohort_table2(targ_clean, "TARGET_QCclean_n247", include_mna = FALSE),
  run_cohort_table2(vers, "Versteeg", include_mna = TRUE)
)

write.csv(table2, file.path(tab_dir, "Table2_OAZ2_MYCN_mRNA_correlation.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Table 3: Primary OAZ2 vs MYCN-157 (Unweighted) & Partial Spearman | MYCN mRNA
# ------------------------------------------------------------------------------
run_cohort_table3 <- function(df, cohort_label, n_mapped) {
  bind_rows(
    calc_mycn157_cor(df, cohort_label, "Overall", "OAZ2", "MYCN", "MYCN157_unweighted", n_mapped),
    calc_mycn157_cor(
      df[!is.na(df$MNA) & df$MNA == 0L, , drop = FALSE],
      cohort_label, "non-MNA", "OAZ2", "MYCN", "MYCN157_unweighted", n_mapped
    ),
    calc_mycn157_cor(
      df[!is.na(df$MNA) & df$MNA == 1L, , drop = FALSE],
      cohort_label, "MNA", "OAZ2", "MYCN", "MYCN157_unweighted", n_mapped
    )
  )
}

table3 <- bind_rows(
  run_cohort_table3(seqc, "SEQC", "156/157"),
  run_cohort_table3(targ, "TARGET", "156/157"),
  run_cohort_table3(vers, "Versteeg", "156/157")
)

write.csv(table3, file.path(tab_dir, "Table3_OAZ2_MYCN157_partial_correlation.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. SuppTable: MYCN-157 Sensitivity Correlations
# ------------------------------------------------------------------------------
supp_rows <- list()

# 5a. Weighted score (MYCN157_weighted) across SEQC, TARGET, Versteeg x {Overall, non-MNA, MNA}
for (info in list(
  list(df = seqc, nm = "SEQC"),
  list(df = targ, nm = "TARGET"),
  list(df = vers, nm = "Versteeg")
)) {
  df <- info$df
  nm <- info$nm
  supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
    df, nm, "Overall", "OAZ2", "MYCN", "MYCN157_weighted", "156/157",
    sensitivity_label = "Weighted_MYCN157_score"
  )
  supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
    df[!is.na(df$MNA) & df$MNA == 0L, , drop = FALSE],
    nm, "non-MNA", "OAZ2", "MYCN", "MYCN157_weighted", "156/157",
    sensitivity_label = "Weighted_MYCN157_score"
  )
  supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
    df[!is.na(df$MNA) & df$MNA == 1L, , drop = FALSE],
    nm, "MNA", "OAZ2", "MYCN", "MYCN157_weighted", "156/157",
    sensitivity_label = "Weighted_MYCN157_score"
  )
}

# 5b. non-MNA-only re-z score (MYCN157_nonMNA_rez) in non-MNA of SEQC, TARGET, Versteeg
for (info in list(
  list(df = seqc, nm = "SEQC"),
  list(df = targ, nm = "TARGET"),
  list(df = vers, nm = "Versteeg")
)) {
  df <- info$df
  nm <- info$nm
  supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
    df[!is.na(df$MNA) & df$MNA == 0L, , drop = FALSE],
    nm, "non-MNA", "OAZ2", "MYCN", "MYCN157_nonMNA_rez", "156/157",
    sensitivity_label = "NonMNA_only_reZ_MYCN157"
  )
}

# 5c. TARGET QC-clean excluding QC_sex_mismatch == TRUE (Overall n=247, non-MNA n=173, MNA n=68)
#     plus COG High-Risk non-MNA (n=145 primary vs n=143 QC-clean)
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  targ_clean, "TARGET_QCclean", "Overall", "OAZ2", "MYCN", "MYCN157_unweighted", "156/157",
  sensitivity_label = "TARGET_QCclean_excl_sex_mismatch"
)
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  targ_clean[!is.na(targ_clean$MNA) & targ_clean$MNA == 0L, , drop = FALSE],
  "TARGET_QCclean", "non-MNA", "OAZ2", "MYCN", "MYCN157_unweighted", "156/157",
  sensitivity_label = "TARGET_QCclean_excl_sex_mismatch"
)
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  targ_clean[!is.na(targ_clean$MNA) & targ_clean$MNA == 1L, , drop = FALSE],
  "TARGET_QCclean", "MNA", "OAZ2", "MYCN", "MYCN157_unweighted", "156/157",
  sensitivity_label = "TARGET_QCclean_excl_sex_mismatch"
)

targ_cog_hr_nonmna <- targ[!is.na(targ$MNA) & targ$MNA == 0L &
                             !is.na(targ$COG_risk_group) & targ$COG_risk_group == "high_risk", , drop = FALSE]
targ_qcclean_cog_hr_nonmna <- targ_clean[!is.na(targ_clean$MNA) & targ_clean$MNA == 0L &
                                           !is.na(targ_clean$COG_risk_group) & targ_clean$COG_risk_group == "high_risk", , drop = FALSE]

supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  targ_cog_hr_nonmna, "TARGET", "COG_HR_non-MNA", "OAZ2", "MYCN", "MYCN157_unweighted", "156/157",
  sensitivity_label = "TARGET_COG_HR_nonMNA_primary_n145"
)
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  targ_qcclean_cog_hr_nonmna, "TARGET_QCclean", "COG_HR_non-MNA", "OAZ2", "MYCN", "MYCN157_unweighted", "156/157",
  sensitivity_label = "TARGET_COG_HR_nonMNA_QCclean_n143"
)

# 5d. TARGET R2-reporter reference (optional; requires legacy TARGET_patient_level.csv & MYCN_2470838)
if (all(c("OAZ2_log2_R2_ref", "MYCN_2470838") %in% names(targ)) &&
    sum(!is.na(targ$OAZ2_log2_R2_ref) & !is.na(targ$MYCN_2470838)) >= 10L) {
  supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
    targ, "TARGET", "Overall", "OAZ2_log2_R2_ref", "MYCN_2470838", "MYCN157_unweighted", "156/157",
    sensitivity_label = "TARGET_R2_reporter_reference"
  )
  supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
    targ[!is.na(targ$MNA) & targ$MNA == 0L, , drop = FALSE],
    "TARGET", "non-MNA", "OAZ2_log2_R2_ref", "MYCN_2470838", "MYCN157_unweighted", "156/157",
    sensitivity_label = "TARGET_R2_reporter_reference"
  )
  supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
    targ[!is.na(targ$MNA) & targ$MNA == 1L, , drop = FALSE],
    "TARGET", "MNA", "OAZ2_log2_R2_ref", "MYCN_2470838", "MYCN157_unweighted", "156/157",
    sensitivity_label = "TARGET_R2_reporter_reference"
  )
}

# 5e. Versteeg probe-selection sensitivities:
#   (a) MYCN157_maxmean_probe with primary OAZ2/MYCN
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  vers, "Versteeg", "Overall", "OAZ2", "MYCN", "MYCN157_maxmean_probe", "156/157",
  sensitivity_label = "Versteeg_MYCN157_maxmean_probe"
)
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  vers[!is.na(vers$MNA) & vers$MNA == 0L, , drop = FALSE],
  "Versteeg", "non-MNA", "OAZ2", "MYCN", "MYCN157_maxmean_probe", "156/157",
  sensitivity_label = "Versteeg_MYCN157_maxmean_probe"
)
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  vers[!is.na(vers$MNA) & vers$MNA == 1L, , drop = FALSE],
  "Versteeg", "MNA", "OAZ2", "MYCN", "MYCN157_maxmean_probe", "156/157",
  sensitivity_label = "Versteeg_MYCN157_maxmean_probe"
)

#   (b) OAZ2_all2_log2 + MYCN_all10_log2 with MYCN157_unweighted
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  vers, "Versteeg", "Overall", "OAZ2_all2_log2", "MYCN_all10_log2", "MYCN157_unweighted", "156/157",
  sensitivity_label = "Versteeg_all_probes_OAZ2_2_MYCN_10"
)
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  vers[!is.na(vers$MNA) & vers$MNA == 0L, , drop = FALSE],
  "Versteeg", "non-MNA", "OAZ2_all2_log2", "MYCN_all10_log2", "MYCN157_unweighted", "156/157",
  sensitivity_label = "Versteeg_all_probes_OAZ2_2_MYCN_10"
)
supp_rows[[length(supp_rows) + 1L]] <- calc_mycn157_cor(
  vers[!is.na(vers$MNA) & vers$MNA == 1L, , drop = FALSE],
  "Versteeg", "MNA", "OAZ2_all2_log2", "MYCN_all10_log2", "MYCN157_unweighted", "156/157",
  sensitivity_label = "Versteeg_all_probes_OAZ2_2_MYCN_10"
)

supp_table <- bind_rows(supp_rows)
write.csv(supp_table, file.path(tab_dir, "SuppTable_MYCN157_sensitivity_correlations.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. Verification & Console Audit Printout
# ------------------------------------------------------------------------------
cat("\n=== Table 1: Cohort Characteristics ===\n")
print(table1[, c("cohort", "n_total", "n_OS_nonmissing", "OS_events", "median_followup_revKM_years",
                 "MNA_count", "nonMNA_count", "MNA_missing", "Stage4_count", "COG_high_risk_count")])

cat("\n=== Table 2: OAZ2 vs MYCN mRNA Correlation ===\n")
print(table2[, c("cohort", "subgroup", "n", "pearson_r", "pearson_ci_low_fisherz",
                 "pearson_ci_high_fisherz", "pearson_p", "spearman_rho", "spearman_p",
                 "mna_adj_pearson_r", "mna_adj_pearson_p", "mna_adj_spearman_rho", "mna_adj_spearman_p")])

cat("\n=== Table 3: OAZ2 vs MYCN-157 & Partial Spearman | MYCN mRNA ===\n")
print(table3[, c("cohort", "subgroup", "n", "spearman_rho", "spearman_p",
                 "partial_spearman_rho", "partial_spearman_p")])

cat("\n=== SuppTable: MYCN-157 Sensitivity Correlations ===\n")
print(supp_table[, c("sensitivity_analysis", "cohort", "subgroup", "n",
                     "spearman_rho", "spearman_p", "partial_spearman_rho", "partial_spearman_p")])

# Core NA verification
core_t2_cols <- c("n", "pearson_r", "pearson_ci_low_fisherz", "pearson_ci_high_fisherz", "pearson_p",
                  "boot_se_pearson", "boot_ci_low_pearson", "boot_ci_high_pearson",
                  "spearman_rho", "spearman_p")
core_t3_cols <- c("n", "spearman_rho", "spearman_ci_low_fisherz", "spearman_ci_high_fisherz",
                  "boot_se_spearman", "boot_ci_low_spearman", "boot_ci_high_spearman", "spearman_p",
                  "partial_spearman_rho", "partial_spearman_stat", "partial_spearman_p",
                  "boot_se_partial_spearman", "boot_ci_low_partial_spearman", "boot_ci_high_partial_spearman")

stopifnot(nrow(table1) == 4, nrow(table2) == 11, nrow(table3) == 9, nrow(supp_table) == 26)
stopifnot(sum(is.na(table2[, core_t2_cols])) == 0)
stopifnot(sum(is.na(table2[table2$subgroup == "Overall", c("mna_adj_n", "mna_adj_pearson_r", "mna_adj_pearson_p", "mna_adj_spearman_rho", "mna_adj_spearman_p")])) == 0)
stopifnot(sum(is.na(table3[, core_t3_cols])) == 0)
stopifnot(sum(is.na(supp_table[, core_t3_cols])) == 0)
cat("\nALL CORRELATION VERIFICATION CHECKS PASSED (0 NAs in core statistics).\n")
