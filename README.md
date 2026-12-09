# Code_for_public_neuroblastoma_data_analysis

Minimal, review-ready R analysis codebase covering three non-overlapping neuroblastoma cohorts (**SEQC** `GSE62564`, *n* = 498; **TARGET** `nbl_target_2018_pub`, *n* = 249; **Versteeg** `GSE16476` + `GPL570`, *n* = 88). 

## Directory Structure

```text
.
├── .gitignore
├── LICENSE
├── README.md
└── scripts/
    ├── config.R                            # Centralized relative directory & metadata paths
    ├── 00_download_data.R                  # Download public datasets from NCBI GEO & cBioPortal DataHub
    ├── 01_qc_and_preprocess.R              # Sex-chromosome sample-identity QC & scale audit
    ├── 02_mycn157_scoring.R                # Probe/transcript mapping & MYCN-157 scoring
    ├── 03_correlation_and_mycn157.R        # Cohort table, OAZ2-MYCN correlation, MYCN-157 partial Spearman
    ├── 04_survival_cox_km.R                # Cox interaction/stratified models, PH tests, Kaplan-Meier
    ├── 05_export_supplementary_tables.R    # Export multi-tab Excel workbook (Table S1a–S1f)
    ├── 06_generate_submission_figures.R    # Export clean publication-grade vector PDF figures
    └── run_all.R                           # Sequential end-to-end runner
```
