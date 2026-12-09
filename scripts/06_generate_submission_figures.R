#!/usr/bin/env Rscript
# ==============================================================================
# 06_generate_submission_figures.R
# Generate Clean, Publication-Spec Pure Vector Figures (Illustrator/Journal Ready)
# Output: figures/*.pdf
# Design:
# - Pure vector PDFs (width <= 180 mm [7.00 in = 504 pts], 0 embedded rasters).
# - NO top banner titles/subtitles, NO bottom explanatory footnotes/captions,
#   NO monospace text cards, NO hardcoded A/B/C sub-panel letters.
# - Dynamic data/statistics read directly from tables/*.csv and data_clean/*.csv.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(scales)
  library(ggplot2)
  library(patchwork)
  library(survival)
  library(ggsurvfit)
})

options(stringsAsFactors = FALSE)

# 1. Resolve Paths & Read Verified Data / Tables Dynamically -------------------
source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
ensure_dirs(FIG_DIR)
clean_dir <- CLEAN_DIR
tab_dir   <- TAB_DIR
sub_dir   <- FIG_DIR

seqc <- fread(file.path(clean_dir, "SEQC_GSE62564_clean.csv"), data.table = FALSE)
targ <- fread(file.path(clean_dir, "TARGET_249_clean.csv"), data.table = FALSE)
ver  <- fread(file.path(clean_dir, "Versteeg_88_clean.csv"), data.table = FALSE)

t1   <- fread(file.path(tab_dir, "Table1_cohort_characteristics.csv"), data.table = FALSE)
t2   <- fread(file.path(tab_dir, "Table2_OAZ2_MYCN_mRNA_correlation.csv"), data.table = FALSE)
t3   <- fread(file.path(tab_dir, "Table3_OAZ2_MYCN157_partial_correlation.csv"), data.table = FALSE)
t4   <- fread(file.path(tab_dir, "Table4_Cox_interaction_and_stratified.csv"), data.table = FALSE)
t5   <- fread(file.path(tab_dir, "Table5_KM_summary.csv"), data.table = FALSE)

# Okabe-Ito Colorblind-Safe Palette
COL_BLUE   <- "#0072B2"
COL_ORANGE <- "#D55E00"
COL_GREEN  <- "#009E73"
COL_PURPLE <- "#CC79A7"
COL_GREY   <- "#999999"
COL_DARK   <- "#222222"

fmt_p <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) return("NA")
    if (x < 0.001) return(formatC(x, format = "e", digits = 2))
    if (x < 0.01)  return(sprintf("%.4f", x))
    sprintf("%.3f", x)
  }, character(1))
}

fmt_hr <- function(hr, lo, hi) sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)

theme_clean <- function(base_size = 8.5) {
  theme_bw(base_size = base_size, base_family = "Helvetica") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#ECECEC", linewidth = 0.35),
      panel.border = element_rect(color = "#333333", linewidth = 0.6),
      axis.text = element_text(color = "#222222", size = base_size - 0.5),
      axis.title = element_text(color = "#111111", size = base_size, face = "bold"),
      plot.title = element_text(color = "#111111", size = base_size + 0.5, face = "bold", hjust = 0),
      plot.subtitle = element_text(color = "#333333", size = base_size - 0.8, hjust = 0, lineheight = 1.15),
      strip.background = element_rect(fill = "#F3F5F7", color = "#333333", linewidth = 0.5),
      strip.text = element_text(color = "#111111", size = base_size, face = "bold"),
      legend.title = element_text(size = base_size - 0.5, face = "bold"),
      legend.text = element_text(size = base_size - 0.5),
      legend.key = element_blank()
    )
}

# ==============================================================================
# 1. FigureA_OAZ2_MYCN_mRNA_correlation_clean.pdf
# ==============================================================================
message("[1/5] Generating FigureA_OAZ2_MYCN_mRNA_correlation_clean.pdf...")

t2_main <- t2 %>% filter(cohort %in% c("SEQC", "TARGET", "Versteeg"))
figA_rows <- list()
for (coh in c("SEQC", "TARGET", "Versteeg")) {
  sub_c <- t2_main %>% filter(cohort == coh)
  r_ov  <- sub_c %>% filter(subgroup == "Overall")
  r_non <- sub_c %>% filter(subgroup == "non-MNA")
  r_mna <- sub_c %>% filter(subgroup == "MNA")

  z_adj  <- atanh(r_ov$mna_adj_pearson_r)
  se_adj <- 1 / sqrt(r_ov$mna_adj_n - 3)
  ci_adj <- tanh(z_adj + c(-1, 1) * qnorm(0.975) * se_adj)

  figA_rows[[length(figA_rows) + 1]] <- data.frame(
    cohort = coh,
    estimand = c("Overall (unadjusted)", "Overall (MNA-adjusted)", "non-MNA", "MNA"),
    n = c(r_ov$n, r_ov$mna_adj_n, r_non$n, r_mna$n),
    r = c(r_ov$pearson_r, r_ov$mna_adj_pearson_r, r_non$pearson_r, r_mna$pearson_r),
    ci_low = c(r_ov$pearson_ci_low_fisherz, ci_adj[1], r_non$pearson_ci_low_fisherz, r_mna$pearson_ci_low_fisherz),
    ci_high = c(r_ov$pearson_ci_high_fisherz, ci_adj[2], r_non$pearson_ci_high_fisherz, r_mna$pearson_ci_high_fisherz),
    p_val = c(r_ov$pearson_p, r_ov$mna_adj_pearson_p, r_non$pearson_p, r_mna$pearson_p),
    stringsAsFactors = FALSE
  )
}

figA_df <- bind_rows(figA_rows) %>%
  mutate(
    cohort_label = factor(
      cohort,
      levels = c("SEQC", "TARGET", "Versteeg"),
      labels = c(
        paste0("SEQC (n = ", t1$n_total[t1$cohort == "SEQC"], ")"),
        paste0("TARGET (n = ", t1$n_total[t1$cohort == "TARGET"], ")"),
        paste0("Versteeg (n = ", t1$n_total[t1$cohort == "Versteeg"], ")")
      )
    ),
    estimand = factor(
      estimand,
      levels = rev(c("Overall (unadjusted)", "Overall (MNA-adjusted)", "non-MNA", "MNA"))
    ),
    label_txt = sprintf("r = %+.3f [%+.2f, %+.2f], p = %s (n=%d)", r, ci_low, ci_high, fmt_p(p_val), n)
  )

est_cols <- c(
  "Overall (unadjusted)"   = COL_ORANGE,
  "Overall (MNA-adjusted)" = COL_GREEN,
  "non-MNA"                = COL_BLUE,
  "MNA"                    = COL_PURPLE
)

p_figA <- ggplot(figA_df, aes(x = r, y = estimand, fill = estimand)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#444444", linewidth = 0.5) +
  geom_col(width = 0.62, alpha = 0.88, color = "#222222", linewidth = 0.3) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.22, linewidth = 0.55, color = "#111111") +
  geom_text(aes(x = 0.34, label = label_txt), hjust = 0, size = 2.55, family = "Helvetica", color = "#111111") +
  facet_wrap(~ cohort_label, ncol = 1, scales = "fixed") +
  scale_fill_manual(values = est_cols, guide = "none") +
  scale_x_continuous(limits = c(-0.78, 1.32), breaks = seq(-0.8, 0.4, by = 0.2), expand = c(0.01, 0)) +
  labs(x = "Pearson correlation r (95% CI)", y = NULL) +
  theme_clean(base_size = 8.5) +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text = element_text(hjust = 0, size = 8.6),
    plot.margin = margin(4, 8, 4, 4)
  )

pdf(file.path(sub_dir, "FigureA_OAZ2_MYCN_mRNA_correlation_clean.pdf"), width = 7.0, height = 4.40, family = "Helvetica", useDingbats = FALSE)
print(p_figA)
dev.off()

# ==============================================================================
# 2. FigureB_OAZ2_vs_MYCN157_Overall_clean.pdf
# ==============================================================================
message("[2/5] Generating FigureB_OAZ2_vs_MYCN157_Overall_clean.pdf...")

make_mna_label <- function(x) {
  factor(
    ifelse(is.na(x), "Unknown", ifelse(x == 1, "MNA", "non-MNA")),
    levels = c("non-MNA", "MNA", "Unknown")
  )
}
seqc$MNA_grp <- make_mna_label(seqc$MNA)
targ$MNA_grp <- make_mna_label(targ$MNA)
ver$MNA_grp  <- make_mna_label(ver$MNA)

build_figB_panel <- function(df, coh_name, title_lbl, x_lbl, show_y = FALSE, keep_legend = FALSE) {
  r_t3 <- t3 %>% filter(cohort == coh_name, subgroup == "Overall")
  sub_txt <- sprintf(
    "Spearman rho = %.3f (p = %s)\nPartial rho | MYCN = %.3f (p = %s)",
    r_t3$spearman_rho, fmt_p(r_t3$spearman_p),
    r_t3$partial_spearman_rho, fmt_p(r_t3$partial_spearman_p)
  )
  df_ord <- df %>% arrange(desc(is.na(MNA)), MNA)

  ggplot(df_ord, aes(x = OAZ2, y = MYCN157_unweighted)) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "#888888", linewidth = 0.35) +
    geom_point(aes(color = MNA_grp), size = 1.25, alpha = 0.72, show.legend = keep_legend) +
    geom_smooth(method = "lm", formula = y ~ x, color = COL_DARK, fill = "#CCCCCC", alpha = 0.28, linewidth = 0.75) +
    scale_color_manual(
      values = c("non-MNA" = COL_BLUE, "MNA" = COL_ORANGE, "Unknown" = COL_GREY),
      drop = FALSE,
      name = "MYCN status"
    ) +
    guides(color = guide_legend(override.aes = list(size = 2.4, alpha = 1))) +
    labs(
      title = sprintf("%s (n = %d)", title_lbl, r_t3$n),
      subtitle = sub_txt,
      x = x_lbl,
      y = if (show_y) "MYCN-157 score (z-score)" else NULL
    ) +
    theme_clean(base_size = 8.0) +
    theme(
      plot.title = element_text(size = 8.8, face = "bold"),
      plot.subtitle = element_text(size = 7.2, lineheight = 1.15, margin = margin(b = 3))
    )
}

pB_seqc <- build_figB_panel(seqc, "SEQC",     "SEQC",     "OAZ2 (log2 RPM)",  show_y = TRUE,  keep_legend = TRUE)
pB_targ <- build_figB_panel(targ, "TARGET",   "TARGET",   "OAZ2 (log2 RMA)",  show_y = FALSE, keep_legend = FALSE)
pB_ver  <- build_figB_panel(ver,  "Versteeg", "Versteeg", "OAZ2 (MAS5 log2)", show_y = FALSE, keep_legend = FALSE)

p_figB <- (pB_seqc + pB_targ + pB_ver) +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "bottom", plot.margin = margin(4, 5, 2, 4))

pdf(file.path(sub_dir, "FigureB_OAZ2_vs_MYCN157_Overall_clean.pdf"), width = 7.0, height = 2.95, family = "Helvetica", useDingbats = FALSE)
print(p_figB)
dev.off()

# ==============================================================================
# 3. FigureC_OAZ2_vs_MYCN157_nonMNA_clean.pdf
# ==============================================================================
message("[3/5] Generating FigureC_OAZ2_vs_MYCN157_nonMNA_clean.pdf...")

build_figC_panel <- function(df, coh_name, title_lbl, x_lbl, show_y = FALSE) {
  df_non <- df %>% filter(MNA == 0)
  r_t3 <- t3 %>% filter(cohort == coh_name, subgroup == "non-MNA")
  sub_txt <- sprintf(
    "Spearman rho = %.3f (p = %s)\nPartial rho | MYCN = %.3f (p = %s)",
    r_t3$spearman_rho, fmt_p(r_t3$spearman_p),
    r_t3$partial_spearman_rho, fmt_p(r_t3$partial_spearman_p)
  )

  ggplot(df_non, aes(x = OAZ2, y = MYCN157_unweighted)) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "#888888", linewidth = 0.35) +
    geom_point(color = COL_BLUE, size = 1.35, alpha = 0.65) +
    geom_smooth(method = "lm", formula = y ~ x, color = COL_ORANGE, fill = COL_ORANGE, alpha = 0.18, linewidth = 0.8) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = COL_DARK, linetype = "dashed", linewidth = 0.55) +
    labs(
      title = sprintf("%s non-MNA (n = %d)", title_lbl, r_t3$n),
      subtitle = sub_txt,
      x = x_lbl,
      y = if (show_y) "MYCN-157 score (z-score)" else NULL
    ) +
    theme_clean(base_size = 8.0) +
    theme(
      plot.title = element_text(size = 8.8, face = "bold"),
      plot.subtitle = element_text(size = 7.2, lineheight = 1.15, margin = margin(b = 3)),
      plot.margin = margin(4, 5, 4, 4)
    )
}

pC_seqc <- build_figC_panel(seqc, "SEQC",     "SEQC",     "OAZ2 (log2 RPM)",  show_y = TRUE)
pC_targ <- build_figC_panel(targ, "TARGET",   "TARGET",   "OAZ2 (log2 RMA)",  show_y = FALSE)
pC_ver  <- build_figC_panel(ver,  "Versteeg", "Versteeg", "OAZ2 (MAS5 log2)", show_y = FALSE)

p_figC <- (pC_seqc + pC_targ + pC_ver) + plot_layout(ncol = 3)

pdf(file.path(sub_dir, "FigureC_OAZ2_vs_MYCN157_nonMNA_clean.pdf"), width = 7.0, height = 2.75, family = "Helvetica", useDingbats = FALSE)
print(p_figC)
dev.off()

# ==============================================================================
# 4. FigureD_OS_ForestPlot_clean.pdf
# ==============================================================================
message("[4/5] Generating FigureD_OS_ForestPlot_clean.pdf...")

get_t4_row <- function(mid, trm = "OAZ2_z") {
  r <- t4 %>% filter(model_id == mid, term == trm)
  if (nrow(r) != 1) stop("Expected 1 row in Table4 for ", mid, " / ", trm)
  r
}

p_int_seqc <- get_t4_row("SEQC_Overall_Interaction_Adj", "OAZ2_z:MNA")$p_LRT_term
p_int_targ <- get_t4_row("TARGET_Overall_Interaction_AgeCont_strataStage4", "OAZ2_z:MNA")$p_LRT_term
p_int_ver  <- get_t4_row("Versteeg_Overall_Interaction_Adj", "OAZ2_z:MNA")$p_LRT_term

r_o1 <- get_t4_row("SEQC_Overall_Marginal_Unadj", "OAZ2_z")
r_o2 <- get_t4_row("TARGET_Overall_Marginal_Unadj", "OAZ2_z")
r_o3 <- get_t4_row("Versteeg_Overall_Marginal_Unadj", "OAZ2_z")

r_d1 <- get_t4_row("SEQC_nonMNA_Adj", "OAZ2_z")
r_d2 <- get_t4_row("TARGET_nonMNA_AgeCont", "OAZ2_z")
r_d3 <- get_t4_row("TARGET_COG_HR_nonMNA_AgeCont", "OAZ2_z")
r_d4 <- get_t4_row("Versteeg_nonMNA_Adj", "OAZ2_z")

figD_df <- data.frame(
  row_id = factor(9:1, levels = 1:9),
  is_header = c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
  cohort_lbl = c(
    "Overall (unadjusted)",
    "SEQC Overall",
    "TARGET Overall",
    "Versteeg Overall",
    "non-MNA (multivariable adjusted)",
    "SEQC non-MNA",
    "TARGET all non-MNA",
    "TARGET COG HR non-MNA",
    "Versteeg non-MNA"
  ),
  covar_lbl = c(
    "",
    "Unadjusted",
    "Unadjusted",
    "Unadjusted",
    "",
    "Age >= 18m + Stage 4",
    "Age continuous",
    "Age continuous",
    "Age > 1y + Stage 4"
  ),
  n_events_lbl = c(
    "",
    sprintf("%d / %d", r_o1$n_complete, r_o1$events),
    sprintf("%d / %d", r_o2$n_complete, r_o2$events),
    sprintf("%d / %d", r_o3$n_complete, r_o3$events),
    "",
    sprintf("%d / %d", r_d1$n_complete, r_d1$events),
    sprintf("%d / %d", r_d2$n_complete, r_d2$events),
    sprintf("%d / %d", r_d3$n_complete, r_d3$events),
    sprintf("%d / %d", r_d4$n_complete, r_d4$events)
  ),
  HR       = c(NA, r_o1$HR, r_o2$HR, r_o3$HR, NA, r_d1$HR, r_d2$HR, r_d3$HR, r_d4$HR),
  CI_low   = c(NA, r_o1$CI95_lower, r_o2$CI95_lower, r_o3$CI95_lower, NA, r_d1$CI95_lower, r_d2$CI95_lower, r_d3$CI95_lower, r_d4$CI95_lower),
  CI_high  = c(NA, r_o1$CI95_upper, r_o2$CI95_upper, r_o3$CI95_upper, NA, r_d1$CI95_upper, r_d2$CI95_upper, r_d3$CI95_upper, r_d4$CI95_upper),
  p_wald   = c(NA, r_o1$p_wald, r_o2$p_wald, r_o3$p_wald, NA, r_d1$p_wald, r_d2$p_wald, r_d3$p_wald, r_d4$p_wald),
  p_int    = c(NA, NA, NA, NA, NA, p_int_seqc, p_int_targ, p_int_targ, p_int_ver),
  col_grp  = c("Header", "Overall", "Overall", "Overall", "Header", "Discovery", "Validation", "Validation", "Validation"),
  stringsAsFactors = FALSE
) %>%
  mutate(
    hr_ci_lbl = ifelse(is_header, "", fmt_hr(HR, CI_low, CI_high)),
    p_lbl     = ifelse(is_header, "", fmt_p(p_wald)),
    pint_lbl  = ifelse(is_header, "", ifelse(is.na(p_int), "-", fmt_p(p_int)))
  )

figD_data <- figD_df %>% filter(!is_header)
figD_hdr  <- figD_df %>% filter(is_header)

pD_left <- ggplot() +
  geom_text(data = figD_hdr,  aes(x = 0.00, y = row_id, label = cohort_lbl), hjust = 0, size = 2.40, fontface = "bold", family = "Helvetica", color = "#333333") +
  geom_text(data = figD_data, aes(x = 0.12, y = row_id, label = cohort_lbl), hjust = 0, size = 2.35, fontface = "bold", family = "Helvetica") +
  geom_text(data = figD_data, aes(x = 2.65, y = row_id, label = covar_lbl),    hjust = 0, size = 2.25, family = "Helvetica", color = "#333333") +
  geom_text(data = figD_data, aes(x = 5.35, y = row_id, label = n_events_lbl), hjust = 0.5, size = 2.30, family = "Helvetica") +
  annotate("text", x = 0.00, y = 9.85, label = "Cohort / Stratum", hjust = 0,   size = 2.45, fontface = "bold") +
  annotate("text", x = 2.65, y = 9.85, label = "Adjustment",       hjust = 0,   size = 2.45, fontface = "bold") +
  annotate("text", x = 5.35, y = 9.85, label = "n / Events",       hjust = 0.5, size = 2.45, fontface = "bold") +
  geom_hline(yintercept = 9.48, linewidth = 0.5, color = "#333333") +
  geom_hline(yintercept = 5.45, linewidth = 0.4, color = "#CCCCCC") +
  scale_x_continuous(limits = c(0, 6.05), expand = c(0, 0)) +
  scale_y_discrete(limits = as.character(1:9), expand = expansion(add = c(0.65, 1.00))) +
  theme_void(base_family = "Helvetica") +
  theme(plot.margin = margin(2, 2, 2, 4))

pD_forest <- ggplot(figD_data, aes(x = HR, y = row_id, color = col_grp, shape = col_grp)) +
  annotate("segment", x = 1, xend = 1, y = 0.40, yend = 9.48, linetype = "dashed", color = "#444444", linewidth = 0.5) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), orientation = "y", width = 0.28, linewidth = 0.7) +
  geom_point(size = 2.5) +
  geom_hline(yintercept = 9.48, linewidth = 0.5, color = "#333333") +
  geom_hline(yintercept = 5.45, linewidth = 0.4, color = "#CCCCCC") +
  annotate("text", x = 0.62, y = 9.85, label = "HR (95% CI)", hjust = 0.5, size = 2.45, fontface = "bold") +
  scale_color_manual(values = c("Overall" = "#555555", "Discovery" = COL_BLUE, "Validation" = COL_GREEN), guide = "none") +
  scale_shape_manual(values = c("Overall" = 16, "Discovery" = 18, "Validation" = 18), guide = "none") +
  scale_x_log10(
    limits = c(0.24, 1.45),
    breaks = c(0.25, 0.5, 1.0, 1.4),
    labels = c("0.25", "0.50", "1.00", "1.40")
  ) +
  scale_y_discrete(limits = as.character(1:9), expand = expansion(add = c(0.65, 1.00))) +
  labs(x = "HR per 1-SD OAZ2", y = NULL) +
  theme_clean(base_size = 7.8) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(size = 7.8),
    panel.border = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.line.x = element_line(color = "#333333", linewidth = 0.5),
    plot.margin = margin(2, 2, 2, 2)
  )

pD_right <- ggplot(figD_data, aes(y = row_id)) +
  geom_text(aes(x = 0.05, label = hr_ci_lbl), hjust = 0,   size = 2.30, family = "Helvetica") +
  geom_text(aes(x = 1.88, label = p_lbl),     hjust = 0.5, size = 2.30, family = "Helvetica") +
  geom_text(aes(x = 2.75, label = pint_lbl),  hjust = 0.5, size = 2.30, family = "Helvetica") +
  annotate("text", x = 0.05, y = 9.85, label = "HR (95% CI)", hjust = 0,   size = 2.45, fontface = "bold") +
  annotate("text", x = 1.88, y = 9.85, label = "p",           hjust = 0.5, size = 2.45, fontface = "bold") +
  annotate("text", x = 2.75, y = 9.85, label = "p_int",       hjust = 0.5, size = 2.45, fontface = "bold") +
  geom_hline(yintercept = 9.48, linewidth = 0.5, color = "#333333") +
  geom_hline(yintercept = 5.45, linewidth = 0.4, color = "#CCCCCC") +
  scale_x_continuous(limits = c(0, 3.25), expand = c(0, 0)) +
  scale_y_discrete(limits = as.character(1:9), expand = expansion(add = c(0.65, 1.00))) +
  theme_void(base_family = "Helvetica") +
  theme(plot.margin = margin(2, 4, 2, 2))

p_figD <- (pD_left | pD_forest | pD_right) + plot_layout(widths = c(3.05, 1.20, 1.65))

pdf(file.path(sub_dir, "FigureD_OS_ForestPlot_clean.pdf"), width = 7.0, height = 3.55, family = "Helvetica", useDingbats = FALSE)
print(p_figD)
dev.off()

# ==============================================================================
# 5. FigureE_KM_OS_3cohort_clean.pdf (Overall top row + non-MNA 2x2 grid)
# ==============================================================================
build_km_clean_panel <- function(df, coh_name, sub_name, ep_name, panel_title,
                                 x_breaks_override = NULL, base_sz = 7.8, rt_sz = 2.15,
                                 title_sz = 8.6, sub_sz = 7.1, leg_sz = 7.0,
                                 multiline_sub = FALSE) {
  sub <- df[complete.cases(df[, c("OS_days", "OS_event", "OAZ2")]), , drop = FALSE]
  med_val <- median(sub$OAZ2)
  sub$KM_group <- factor(ifelse(sub$OAZ2 >= med_val, "High", "Low"), levels = c("High", "Low"))
  sub$time_years <- sub$OS_days / 365.25
  sub$ev <- sub$OS_event

  s_ge_hi <- t5 %>% filter(cohort == coh_name, subgroup == sub_name, endpoint == ep_name, split_rule == "ge_median", KM_group == "High")
  max_yr <- s_ge_hi$max_followup_years
  if (is.null(x_breaks_override)) {
    max_tick <- if (coh_name == "SEQC") 18 else if (coh_name == "TARGET") 16 else 18
    x_breaks <- seq(0, max_tick, by = 2)
  } else {
    x_breaks <- x_breaks_override
    max_tick <- max(x_breaks)
  }
  x_lim_max <- max(max_tick + 0.4, max_yr + 0.4)

  fit <- survfit2(Surv(time_years, ev) ~ KM_group, data = sub)

  sub_sep <- if (multiline_sub) "\n" else " | "
  sub_lbl <- sprintf(
    "n = %d, Events = %d%sLog-rank p = %s",
    s_ge_hi$n_total_subgroup, s_ge_hi$events_total_subgroup, sub_sep, fmt_p(s_ge_hi$logrank_p)
  )

  p_km <- ggsurvfit(fit, linewidth = 0.78) +
    add_confidence_interval(alpha = 0.14) +
    add_censor_mark(size = 1.0, alpha = 0.65) +
    add_risktable(
      times = x_breaks,
      risktable_stats = "n.risk",
      risktable_group = "strata",
      size = rt_sz,
      theme = list(
        theme_risktable_default(axis.text.y.size = leg_sz - 0.2, plot.title.size = leg_sz),
        theme(
          axis.title.y = element_text(size = leg_sz - 0.2, margin = margin(r = 5)),
          axis.text.y = element_text(size = leg_sz - 0.2, margin = margin(r = 3)),
          plot.margin = margin(2, 5, 2, 7)
        )
      )
    ) +
    scale_color_manual(values = c("High" = COL_BLUE, "Low" = COL_ORANGE)) +
    scale_fill_manual(values  = c("High" = COL_BLUE, "Low" = COL_ORANGE)) +
    scale_x_continuous(breaks = x_breaks, expand = expansion(mult = c(0.05, 0.03))) +
    scale_y_continuous(limits = c(0, 1.03), breaks = seq(0, 1, 0.25), labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, x_lim_max), clip = "off") +
    labs(
      title = panel_title,
      subtitle = sub_lbl,
      x = "Time from diagnosis (years)",
      y = "Overall survival"
    ) +
    theme_clean(base_size = base_sz) +
    theme(
      plot.title = element_text(size = title_sz, face = "bold", margin = margin(b = 1)),
      plot.subtitle = element_text(size = sub_sz, margin = margin(b = 3)),
      legend.position = "inside",
      legend.position.inside = c(0.83, 0.85),
      legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
      legend.title = element_blank(),
      legend.text = element_text(size = leg_sz),
      legend.key.size = unit(0.30, "cm"),
      plot.margin = margin(4, 5, 3, 7)
    )

  grDevices::pdf(NULL)
  built_km <- tryCatch(
    ggsurvfit_build(p_km),
    finally = grDevices::dev.off()
  )
  wrap_elements(full = built_km)
}

message("[5/5] Generating FigureE_KM_OS_3cohort_clean.pdf...")
km_ov1 <- build_km_clean_panel(seqc, "SEQC", "Overall", "OS", "SEQC Overall",
                               x_breaks_override = c(0, 5, 10, 15), base_sz = 6.9, rt_sz = 1.85, title_sz = 8.0, sub_sz = 6.3, leg_sz = 6.2, multiline_sub = TRUE)
km_ov2 <- build_km_clean_panel(targ, "TARGET", "Overall", "OS", "TARGET Overall",
                               x_breaks_override = c(0, 5, 10, 15), base_sz = 6.9, rt_sz = 1.85, title_sz = 8.0, sub_sz = 6.3, leg_sz = 6.2, multiline_sub = TRUE)
km_ov3 <- build_km_clean_panel(ver,  "Versteeg", "Overall", "OS_allcause", "Versteeg Overall",
                               x_breaks_override = c(0, 5, 10, 15), base_sz = 6.9, rt_sz = 1.85, title_sz = 8.0, sub_sz = 6.3, leg_sz = 6.2, multiline_sub = TRUE)

km_nm1 <- build_km_clean_panel(seqc %>% filter(MNA == 0), "SEQC", "non-MNA", "OS", "SEQC non-MNA")
km_nm2 <- build_km_clean_panel(targ %>% filter(MNA == 0), "TARGET", "non-MNA", "OS", "TARGET all non-MNA")
km_nm3 <- build_km_clean_panel(targ %>% filter(MNA == 0, COG_risk_group == "high_risk"), "TARGET", "COG_HR_non-MNA", "OS", "TARGET COG HR non-MNA")
km_nm4 <- build_km_clean_panel(ver %>% filter(MNA == 0), "Versteeg", "non-MNA", "OS_allcause", "Versteeg non-MNA")

p_ov_row  <- (km_ov1 | km_ov2 | km_ov3)
p_nm_grid <- (km_nm1 | km_nm2) / (km_nm3 | km_nm4)
p_figE <- p_ov_row / p_nm_grid + plot_layout(heights = c(1.00, 2.00))

pdf(file.path(sub_dir, "FigureE_KM_OS_3cohort_clean.pdf"), width = 7.0, height = 9.00, family = "Helvetica", useDingbats = FALSE)
print(p_figE)
dev.off()

message("All 5 clean submission PDFs generated successfully under ", sub_dir)
