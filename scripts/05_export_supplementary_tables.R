#!/usr/bin/env Rscript
# ==============================================================================
# 05_export_supplementary_tables.R
# Export Multi-Tab First-Submission Supplementary Tables Workbook (Tables S1a-S1f)
# Output: tables/OAZ2_MYCN_FirstSubmission_Supplementary_Tables.xlsx
# Standard libraries only: openxlsx, data.table.
# ==============================================================================

suppressPackageStartupMessages({
  library(openxlsx)
  library(data.table)
})

options(stringsAsFactors = FALSE)

# 1. Resolve Paths -------------------------------------------------------------
source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
ensure_dirs(TAB_DIR)
tab_dir <- TAB_DIR
res_dir <- RES_DIR

req_files <- c(
  file.path(tab_dir, "Table1_cohort_characteristics.csv"),
  file.path(tab_dir, "Table2_OAZ2_MYCN_mRNA_correlation.csv"),
  file.path(tab_dir, "Table3_OAZ2_MYCN157_partial_correlation.csv"),
  file.path(tab_dir, "Table4_Cox_interaction_and_stratified.csv"),
  file.path(tab_dir, "Table5_KM_summary.csv"),
  file.path(res_dir, "MYCN157_unified_id_mapping.csv")
)
for (f in req_files) {
  if (!file.exists(f)) stop("Missing required input file: ", f)
}

t1_raw <- fread(file.path(tab_dir, "Table1_cohort_characteristics.csv"), data.table = FALSE)
t2_raw <- fread(file.path(tab_dir, "Table2_OAZ2_MYCN_mRNA_correlation.csv"), data.table = FALSE)
t3_raw <- fread(file.path(tab_dir, "Table3_OAZ2_MYCN157_partial_correlation.csv"), data.table = FALSE)
t4_raw <- fread(file.path(tab_dir, "Table4_Cox_interaction_and_stratified.csv"), data.table = FALSE)
t5_raw <- fread(file.path(tab_dir, "Table5_KM_summary.csv"), data.table = FALSE)
gmap   <- fread(file.path(res_dir, "MYCN157_unified_id_mapping.csv"), data.table = FALSE)

# 2. Construct Streamlined Main-Analysis Supplementary Tables (S1 - S6) --------

# Table S1: Cohort Summary (3 primary cohorts only)
t1_sub <- t1_raw[t1_raw$cohort %in% c("SEQC", "TARGET", "Versteeg"), ]
table_s1 <- data.frame(
  Cohort_Role = t1_sub$cohort_role,
  Cohort = t1_sub$cohort,
  Accession = t1_sub$dataset_accession,
  Platform = t1_sub$platform,
  Primary_Endpoint = t1_sub$primary_endpoint,
  Total_n = t1_sub$n_total,
  OS_NonMissing_n = t1_sub$n_OS_nonmissing,
  OS_Events = t1_sub$OS_events,
  OS_Event_Pct = t1_sub$OS_event_pct,
  Median_Followup_Years_RevKM = t1_sub$median_followup_revKM_years,
  Median_Followup_Days_RevKM = t1_sub$median_followup_revKM_days,
  RevKM_CI95_Low_Days = t1_sub$median_followup_revKM_95CI_low_days,
  RevKM_CI95_High_Days = t1_sub$median_followup_revKM_95CI_high_days,
  MNA_n = t1_sub$MNA_count,
  MNA_Pct_Known = t1_sub$MNA_pct_known,
  nonMNA_n = t1_sub$nonMNA_count,
  MNA_Missing_n = t1_sub$MNA_missing,
  Age_Median_Years = t1_sub$age_median_years,
  Age_IQR_Years = t1_sub$age_iqr_years,
  High_Age_Cutoff = t1_sub$age_cutoff_definition,
  High_Age_n = t1_sub$age_high_count,
  High_Age_Pct_Known = t1_sub$age_high_pct_known,
  Stage4_n = t1_sub$Stage4_count,
  Stage4_Pct_Known = t1_sub$Stage4_pct_known,
  COG_HighRisk_n = t1_sub$COG_high_risk_count,
  COG_HighRisk_Pct_Known = t1_sub$COG_high_risk_pct_known,
  MYCN157_Mapped_Genes = t1_sub$MYCN157_mapped_genes,
  stringsAsFactors = FALSE
)

# Table S2: Unified MYCN-157 Entrez ID Crosswalk (main-analysis columns only)
table_s2 <- data.frame(
  Entrez_Gene_Id = gmap$Entrez_Gene_Id,
  Canonical_Symbol_Updated = gmap$Canonical_Symbol_Updated,
  Original_Symbol_Valentijn2012 = gmap$Original_Symbol_Valentijn2012,
  MYCN_Regulation_Direction = gmap$Direction,
  Mapped_Cohorts = gmap$Mapped_Cohorts,
  SEQC_Mapped = gmap$SEQC_Mapped,
  SEQC_Symbol = gmap$SEQC_Symbol,
  SEQC_RefSeq_IDs = gmap$SEQC_RefSeq_IDs,
  TARGET_Mapped = gmap$TARGET_Mapped,
  TARGET_Symbol = gmap$TARGET_Symbol,
  Versteeg_Mapped = gmap$Versteeg_Mapped,
  Versteeg_Symbol = gmap$Versteeg_Symbol,
  Versteeg_Probe_IDs = gmap$Versteeg_Probe_IDs,
  Notes = gmap$Notes,
  stringsAsFactors = FALSE
)

# Table S3: OAZ2 vs MYCN mRNA Correlation (3 cohorts x Overall/non-MNA/MNA)
t2_sub <- t2_raw[t2_raw$cohort %in% c("SEQC", "TARGET", "Versteeg"), ]
table_s3 <- data.frame(
  Cohort = t2_sub$cohort,
  Subgroup = t2_sub$subgroup,
  n = t2_sub$n,
  Pearson_r = t2_sub$pearson_r,
  Pearson_CI95_Low_FisherZ = t2_sub$pearson_ci_low_fisherz,
  Pearson_CI95_High_FisherZ = t2_sub$pearson_ci_high_fisherz,
  Pearson_p = t2_sub$pearson_p,
  Spearman_rho = t2_sub$spearman_rho,
  Spearman_p = t2_sub$spearman_p,
  MNA_Adj_Partial_n = t2_sub$mna_adj_n,
  MNA_Adj_Partial_Pearson_r = t2_sub$mna_adj_pearson_r,
  MNA_Adj_Partial_Pearson_p = t2_sub$mna_adj_pearson_p,
  stringsAsFactors = FALSE
)

# Table S4: OAZ2 vs MYCN-157 Partial Spearman Correlation (unweighted main score)
table_s4 <- data.frame(
  Cohort = t3_raw$cohort,
  Subgroup = t3_raw$subgroup,
  n = t3_raw$n,
  Mapped_Genes = t3_raw$n_genes_mapped,
  Spearman_rho = t3_raw$spearman_rho,
  Spearman_CI95_Low_FisherZ = t3_raw$spearman_ci_low_fisherz,
  Spearman_CI95_High_FisherZ = t3_raw$spearman_ci_high_fisherz,
  Spearman_p = t3_raw$spearman_p,
  Partial_Spearman_rho_cond_MYCN_mRNA = t3_raw$partial_spearman_rho,
  Partial_Spearman_Stat = t3_raw$partial_spearman_stat,
  Partial_Spearman_p = t3_raw$partial_spearman_p,
  stringsAsFactors = FALSE
)

# Table S5: Primary Multivariable & Stratified Cox Models (13 converged primary models)
primary_cox_ids <- c(
  "SEQC_Overall_Marginal_Unadj",
  "TARGET_Overall_Marginal_Unadj",
  "Versteeg_Overall_Marginal_Unadj",
  "SEQC_Overall_Interaction_Adj",
  "SEQC_nonMNA_Adj",
  "SEQC_MNA_Adj",
  "TARGET_Overall_Interaction_AgeCont_strataStage4",
  "TARGET_nonMNA_AgeCont",
  "TARGET_COG_HR_nonMNA_AgeCont",
  "TARGET_MNA_AgeCont",
  "Versteeg_Overall_Interaction_Adj",
  "Versteeg_nonMNA_Adj",
  "Versteeg_MNA_Unadj"
)
t4_sub <- t4_raw[t4_raw$model_id %in% primary_cox_ids, ]
t4_sub$model_ord <- match(t4_sub$model_id, primary_cox_ids)
t4_sub <- t4_sub[order(t4_sub$model_ord), ]

table_s5 <- data.frame(
  Cohort = t4_sub$cohort,
  Stratum = t4_sub$subgroup,
  Model_Adjustment = t4_sub$adjustment,
  Term = t4_sub$term,
  Complete_Case_n = t4_sub$n_complete,
  OS_Events = t4_sub$events,
  EPV = t4_sub$epv,
  Within_Subset_OAZ2_1SD = t4_sub$OAZ2_sd_used,
  HR = t4_sub$HR,
  CI95_Lower = t4_sub$CI95_lower,
  CI95_Upper = t4_sub$CI95_upper,
  Wald_p = t4_sub$p_wald,
  Interaction_LRT_p = t4_sub$p_LRT_term,
  OAZ2_PH_Test_p = t4_sub$coxzph_OAZ2_p,
  Global_PH_Test_p = t4_sub$coxzph_global_p,
  Notes = t4_sub$notes,
  stringsAsFactors = FALSE
)

# Table S6: Primary Strict All-Cause OS Kaplan-Meier Summary (ge_median, 10 strata = 20 rows)
t5_sub <- t5_raw[
  t5_raw$split_rule == "ge_median" &
    t5_raw$endpoint %in% c("OS", "OS_allcause") &
    t5_raw$subgroup != "QCclean_COG_HR_nonMNA",
]
table_s6 <- data.frame(
  Cohort = t5_sub$cohort,
  Stratum = t5_sub$subgroup,
  Endpoint = t5_sub$endpoint,
  OAZ2_Median_Cutoff = t5_sub$median_cutoff,
  KM_Group = t5_sub$KM_group,
  n = t5_sub$n_group,
  OS_Events = t5_sub$events_group,
  OS_5yr_Surv = t5_sub$OS_5yr_surv,
  OS_5yr_CI95_Lower = t5_sub$OS_5yr_CI95_lower,
  OS_5yr_CI95_Upper = t5_sub$OS_5yr_CI95_upper,
  Median_OS_Years = t5_sub$median_survival_years,
  Logrank_Chisq = t5_sub$logrank_chisq,
  Logrank_p = t5_sub$logrank_p,
  Max_Followup_Years = t5_sub$max_followup_years,
  stringsAsFactors = FALSE
)

# Contents Index Sheet
contents_df <- data.frame(
  Sheet = c(
    "Table_S1a_Cohorts",
    "Table_S1b_MYCN157_Map",
    "Table_S1c_OAZ2_MYCN_Corr",
    "Table_S1d_MYCN157_Corr",
    "Table_S1e_Cox_OS",
    "Table_S1f_KM_OS"
  ),
  Title = c(
    "Table S1a. Baseline Characteristics of the Three Independent Neuroblastoma Cohorts",
    "Table S1b. Unified Entrez ID and Cross-Cohort Mapping of the MYCN-157 Signature Genes",
    "Table S1c. OAZ2 versus MYCN mRNA Correlations Across Three Independent Cohorts",
    "Table S1d. Ordinary and MYCN-mRNA-Adjusted Partial Spearman Correlations Between OAZ2 and MYCN-157",
    "Table S1e. Multivariable and Stratified Cox Proportional Hazards Models for Strict All-Cause OS",
    "Table S1f. Kaplan-Meier Overall Survival Summary by Within-Stratum Median OAZ2 Expression"
  ),
  Rows = c(
    nrow(table_s1), nrow(table_s2), nrow(table_s3),
    nrow(table_s4), nrow(table_s5), nrow(table_s6)
  ),
  Scope_Note = c(
    "Discovery (SEQC GSE62564) and external validation cohorts (TARGET nbl_target_2018_pub, Versteeg GSE16476; total n = 835).",
    "157 genes (87 UP [MYCN-activated], 70 DOWN [MYCN-repressed]); 156/157 mapped per cohort; unweighted primary score = mean(z_UP) - mean(z_DOWN).",
    "Pearson r (Fisher-z 95% CI), Spearman rho, and MNA-adjusted partial correlation demonstrating Simpson's paradox.",
    "Primary unweighted MYCN-157 score conditioned on MYCN mRNA via ppcor::pcor.test across Overall, non-MNA, and MNA strata.",
    "13 converged primary models (33 term rows, including 3 unadjusted overall models); OAZ2 standardized to 1-SD strictly within each complete-case analyzed subset.",
    "Strict all-cause OS dichotomized at within-stratum median (High >= median vs Low < median) across 10 primary strata."
  ),
  stringsAsFactors = FALSE
)

# 3. Write Formatted Excel Workbook --------------------------------------------
wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10, fontName = "Calibri")

title_style <- createStyle(fontSize = 12, textDecoration = "bold", fontColour = "#1F4E78")
note_style  <- createStyle(fontSize = 9.5, textDecoration = "italic", fontColour = "#444444", wrapText = TRUE)
hdr_style   <- createStyle(
  fontSize = 10, textDecoration = "bold", fontColour = "#FFFFFF",
  fgFill = "#1F4E78", halign = "center", valign = "center",
  border = "TopBottomLeftRight", borderColour = "#D9D9D9", wrapText = TRUE
)
body_style  <- createStyle(
  fontSize = 10, valign = "center",
  border = "TopBottomLeftRight", borderColour = "#E6E6E6"
)
num3_style  <- createStyle(numFmt = "0.000", border = "TopBottomLeftRight", borderColour = "#E6E6E6")
sci_style   <- createStyle(numFmt = "0.00E+00", border = "TopBottomLeftRight", borderColour = "#E6E6E6")

add_formatted_sheet <- function(wb, sheet_name, title_txt, footnote_txt, df, start_row = 4L) {
  addWorksheet(wb, sheet_name, gridLines = TRUE)
  writeData(wb, sheet_name, title_txt, startCol = 1, startRow = 1)
  addStyle(wb, sheet_name, title_style, rows = 1, cols = 1)
  writeData(wb, sheet_name, footnote_txt, startCol = 1, startRow = 2)
  addStyle(wb, sheet_name, note_style, rows = 2, cols = 1)

  writeData(wb, sheet_name, df, startCol = 1, startRow = start_row, headerStyle = hdr_style)
  n_rows <- nrow(df)
  n_cols <- ncol(df)

  if (n_rows > 0L) {
    addStyle(wb, sheet_name, body_style,
             rows = (start_row + 1L):(start_row + n_rows),
             cols = 1:n_cols, gridExpand = TRUE, stack = TRUE)
    for (j in seq_len(n_cols)) {
      cname <- names(df)[j]
      if (is.numeric(df[[j]])) {
        if (grepl("(^|_)(p|Wald_p|LRT_p|Test_p|Pearson_p|Spearman_p)$", cname)) {
          addStyle(wb, sheet_name, sci_style,
                   rows = (start_row + 1L):(start_row + n_rows), cols = j, stack = TRUE)
        } else if (!grepl("(_n$|^Total_n$|^n$|^OS_Events$|^Entrez_Gene_Id$|Days$)", cname)) {
          addStyle(wb, sheet_name, num3_style,
                   rows = (start_row + 1L):(start_row + n_rows), cols = j, stack = TRUE)
        }
      }
    }
  }

  freezePane(wb, sheet_name, firstActiveRow = start_row + 1L, firstActiveCol = 1L)
  setRowHeights(wb, sheet_name, rows = start_row, heights = 24)
  col_widths <- vapply(seq_len(n_cols), function(j) {
    vals <- as.character(df[[j]])
    vals <- vals[!is.na(vals)]
    max_len <- max(c(nchar(names(df)[j]), nchar(vals)), na.rm = TRUE)
    min(max(max_len + 3, 11), 44)
  }, numeric(1))
  setColWidths(wb, sheet_name, cols = 1:n_cols, widths = col_widths)
}

add_formatted_sheet(
  wb, "Contents",
  "Supplementary Data 1 (Additional file 1): Clinical & Transcriptomic Validation Tables (Tables S1a-S1f)",
  "Single-file multi-tab workbook across three independent neuroblastoma cohorts (SEQC GSE62564, TARGET nbl_target_2018_pub, Versteeg GSE16476).",
  contents_df
)

add_formatted_sheet(
  wb, "Table_S1a_Cohorts",
  "Supplementary Data 1 — Table S1a. Baseline Characteristics of the Three Independent Neuroblastoma Cohorts",
  "Follow-up duration estimated via reverse Kaplan-Meier. Strict all-cause mortality (OS) applied uniformly across cohorts.",
  table_s1
)

add_formatted_sheet(
  wb, "Table_S1b_MYCN157_Map",
  "Supplementary Data 1 — Table S1b. Unified Entrez ID and Cross-Cohort Mapping of the MYCN-157 Signature Genes",
  "MYCN_Regulation_Direction per Valentijn et al. (PNAS 2012): UP = MYCN-activated genes (n = 87); DOWN = MYCN-repressed genes (n = 70). Primary unweighted score = mean(z_UP) - mean(z_DOWN); 156/157 genes mapped per cohort.",
  table_s2
)

add_formatted_sheet(
  wb, "Table_S1c_OAZ2_MYCN_Corr",
  "Supplementary Data 1 — Table S1c. OAZ2 versus MYCN mRNA Correlations Across Three Independent Cohorts",
  "Pearson r with analytical Fisher-z 95% CIs, Spearman rho, and MNA-adjusted partial Pearson correlations (complete-case MNA).",
  table_s3
)

add_formatted_sheet(
  wb, "Table_S1d_MYCN157_Corr",
  "Supplementary Data 1 — Table S1d. Ordinary and MYCN-mRNA-Adjusted Partial Spearman Correlations Between OAZ2 and MYCN-157",
  "Primary unweighted MYCN-157 score (156/157 genes per cohort). Partial Spearman conditioned on MYCN mRNA computed via ppcor::pcor.test.",
  table_s4
)

add_formatted_sheet(
  wb, "Table_S1e_Cox_OS",
  "Supplementary Data 1 — Table S1e. Multivariable and Stratified Cox Proportional Hazards Models for Strict All-Cause OS",
  "HRs per 1-SD increase in OAZ2 standardized strictly within each complete-case analyzed subset. Versteeg uses Age > 1y cutoff (univariate in MNA).",
  table_s5
)

add_formatted_sheet(
  wb, "Table_S1f_KM_OS",
  "Supplementary Data 1 — Table S1f. Kaplan-Meier Overall Survival Summary by Within-Stratum Median OAZ2 Expression",
  "Strict all-cause OS dichotomized at exact within-stratum median (High >= median vs Low < median); p-values from two-sided log-rank test.",
  table_s6
)

out_xlsx <- file.path(tab_dir, "OAZ2_MYCN_FirstSubmission_Supplementary_Tables.xlsx")
saveWorkbook(wb, out_xlsx, overwrite = TRUE)
message("Successfully wrote streamlined workbook: ", out_xlsx)
