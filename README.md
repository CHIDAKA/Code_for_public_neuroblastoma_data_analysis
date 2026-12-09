# OAZ2–MYCN Independent 3-Cohort Neuroblastoma Analysis (Clean Review Code)

Minimal, review-ready R analysis codebase covering three non-overlapping neuroblastoma cohorts (**SEQC** `GSE62564`, *n* = 498; **TARGET** `nbl_target_2018_pub`, *n* = 249; **Versteeg** `GSE16476` + `GPL570`, *n* = 88). All relative paths are centralized in `scripts/config.R`.

## Directory Structure

```text
.
├── .gitignore
├── LICENSE
├── README.md
├── resources/
│   ├── MYCN157_genes_with_weights.csv      # 157-gene MYCN transcriptional signature (Valentijn et al., 2012)
│   ├── MYCN157_alias_table.csv             # Official HGNC aliases and Entrez IDs
│   └── MYCN157_unified_id_mapping.csv      # Unified Entrez ID crosswalk across SEQC, TARGET, Versteeg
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

## Quick Start

1. **Install required CRAN packages (tested with R 4.5.3):**
   `data.table`, `dplyr`, `tidyr`, `stringr`, `survival`, `ppcor`, `ggplot2`, `patchwork`, `ggsurvfit`, `scales`, `openxlsx`
2. **Place optional external clinical CSVs in `raw/`** (or override paths via `SEQC_CLINICAL_CSV` / `VERSTEEG_CLINICAL_CSV`):
   - `raw/SEQC_clinical.csv` (patient-level MNA & INSS stage from `GSE49710`; expected columns: `SEQC_ID`, `MYCN_status`, `INSS_stage`, `Stage4`)
   - `raw/Versteeg_clinical.csv` (patient-level survival/clinical export from the R2 Genomics Platform; expected columns: `sample_id`, `OS_days`, `all_cause_death_derived`, `OS_event_R2_NTI`, `mycn_amp`, `age_year`, `agegroup`, `INSS`)
3. **Run the full pipeline from the repository root:**
   ```bash
   Rscript scripts/run_all.R --download
   ```
   *(If `data_clean/` CSVs are already prepared, statistical tables and vector figures can be regenerated directly with scripts `03` through `06`.)*

---

## 日本語概要（レビュー向け簡素化コード一式）

共著者・査読者向けに、作業環境固有の設定やレガシー比較分岐を取り除き、全スクリプトの相対パスを [`scripts/config.R`](scripts/config.R) に集約したクリーンな共有用コードフォルダです。

- **パスの統一**：各解析スクリプト（`00`〜`06`）冒頭は `source("scripts/config.R")` の 1 行のみで `RAW_DIR` / `RES_DIR` / `CLEAN_DIR` / `TAB_DIR` / `FIG_DIR` を参照します。
- **再現実行**：リポジトリ直下から `Rscript scripts/run_all.R --download` でデータ取得から図表出力（`Table S1a–S1f` Excel および純ベクター PDF 図 5 点）まで一括実行できます。
# Code_for_public_neuroblastoma_data_analysis
