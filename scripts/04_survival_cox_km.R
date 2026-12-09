#!/usr/bin/env Rscript
# 04_survival_cox_km.R
# Survival Analyses: Cox Interaction & Stratified Models, PH Diagnostics, Kaplan-Meier

suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
  library(tidyr)
})

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 1. Resolve Paths & Load Clean Data
# ------------------------------------------------------------------------------
source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
ensure_dirs(TAB_DIR)
clean_dir <- CLEAN_DIR
tab_dir   <- TAB_DIR

seqc <- read.csv(file.path(clean_dir, "SEQC_GSE62564_clean.csv"), stringsAsFactors = FALSE)
targ <- read.csv(file.path(clean_dir, "TARGET_249_clean.csv"), stringsAsFactors = FALSE)
ver  <- read.csv(file.path(clean_dir, "Versteeg_88_clean.csv"), stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 2. Helper Functions (Cox + cox.zph + LRT, survSplit, KM, IPD)
# ------------------------------------------------------------------------------
extract_vars_from_rhs <- function(rhs_str) {
  # Strip strata(...) wrappers and split on + / * / :
  cleaned <- gsub("strata\\(([^)]+)\\)", "\\1", rhs_str)
  tokens  <- unlist(strsplit(cleaned, "[+*:,[:space:]]+"))
  tokens  <- unique(tokens[nzchar(tokens)])
  setdiff(tokens, c("OAZ2_z", "1"))
}

fit_cox_standard <- function(df,
                             cohort,
                             cohort_role,
                             analysis_type,
                             model_id,
                             model_label,
                             endpoint,
                             subgroup,
                             adjustment,
                             time_col,
                             event_col,
                             oaz2_col,
                             rhs_str,
                             lrt_drop_term = NULL,
                             notes = "") {
  covars <- extract_vars_from_rhs(rhs_str)
  req_cols <- unique(c(time_col, event_col, oaz2_col, covars))
  missing_cols <- setdiff(req_cols, names(df))
  if (length(missing_cols) > 0) {
    stop("Missing columns in ", cohort, ": ", paste(missing_cols, collapse = ", "))
  }

  cc_mask <- complete.cases(df[, req_cols, drop = FALSE])
  sub <- df[cc_mask, , drop = FALSE]
  n_complete <- nrow(sub)
  events <- sum(sub[[event_col]] == 1)

  # 1-SD Consistency Rule: standardize OAZ2 strictly within this exact complete-case subset
  oaz2_mean <- mean(sub[[oaz2_col]])
  oaz2_sd   <- sd(sub[[oaz2_col]])
  sub$OAZ2_z <- as.numeric(scale(sub[[oaz2_col]], center = TRUE, scale = TRUE))

  fml_str <- paste0("Surv(", time_col, ", ", event_col, ") ~ ", rhs_str)
  fml <- as.formula(fml_str)

  warns <- character(0)
  fit <- withCallingHandlers(
    coxph(fml, data = sub),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  sm <- summary(fit)
  coef_mat <- sm$coefficients
  conf_mat <- sm$conf.int
  terms_nm <- rownames(coef_mat)
  p_terms  <- length(terms_nm)
  epv      <- if (p_terms > 0) events / p_terms else NA_real_

  # Model-level fit statistics
  conc <- unname(sm$concordance[1])
  lrt_stat <- unname(sm$logtest["test"])
  lrt_df   <- unname(sm$logtest["df"])
  lrt_p    <- unname(sm$logtest["pvalue"])

  # Optional nested LRT for interaction term (or other specified term)
  lrt_term_chisq <- NA_real_
  lrt_term_df    <- NA_real_
  lrt_term_p     <- NA_real_
  if (!is.null(lrt_drop_term)) {
    red_fml_str <- if (lrt_drop_term == "OAZ2_z:MNA") {
      sub_rhs <- gsub("OAZ2_z\\s*\\*\\s*MNA", "OAZ2_z + MNA", rhs_str)
      sub_rhs <- gsub("\\+\\s*OAZ2_z:MNA", "", sub_rhs)
      sub_rhs <- gsub("OAZ2_z:MNA\\s*\\+", "", sub_rhs)
      paste0("Surv(", time_col, ", ", event_col, ") ~ ", sub_rhs)
    } else {
      paste0(". ~ . - ", lrt_drop_term)
    }
    fit_red <- suppressWarnings(
      if (lrt_drop_term == "OAZ2_z:MNA") coxph(as.formula(red_fml_str), data = sub)
      else update(fit, as.formula(red_fml_str))
    )
    aov <- anova(fit_red, fit, test = "Chisq")
    lrt_term_chisq <- as.numeric(aov$Chisq[2])
    lrt_term_df    <- as.numeric(aov$Df[2])
    lrt_term_p     <- as.numeric(aov[2, "Pr(>|Chi|)"])
  }

  # cox.zph diagnostics
  zph_warn <- character(0)
  zph_obj <- tryCatch(
    withCallingHandlers(
      cox.zph(fit),
      warning = function(w) {
        zph_warn <<- c(zph_warn, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      zph_warn <<- c(zph_warn, conditionMessage(e))
      NULL
    }
  )

  zph_tbl <- if (!is.null(zph_obj)) as.data.frame(zph_obj$table) else NULL
  zph_global_p <- if (!is.null(zph_tbl) && "GLOBAL" %in% rownames(zph_tbl)) zph_tbl["GLOBAL", "p"] else NA_real_
  zph_oaz2_p   <- if (!is.null(zph_tbl) && "OAZ2_z" %in% rownames(zph_tbl)) zph_tbl["OAZ2_z", "p"] else NA_real_

  # Map cox.zph row names to coefficient terms
  get_zph_val <- function(term_name, col_nm) {
    if (is.null(zph_tbl)) return(NA_real_)
    if (term_name %in% rownames(zph_tbl)) return(zph_tbl[term_name, col_nm])
    # Handle reversed interaction order if any
    if (grepl(":", term_name)) {
      parts <- strsplit(term_name, ":")[[1]]
      rev_nm <- paste(rev(parts), collapse = ":")
      if (rev_nm %in% rownames(zph_tbl)) return(zph_tbl[rev_nm, col_nm])
    }
    NA_real_
  }

  warn_str <- paste(unique(trimws(c(warns, zph_warn))), collapse = " | ")
  if (!nzchar(warn_str)) warn_str <- "none"

  lrt_drop_col <- if (is.null(lrt_drop_term)) rep(NA_character_, length(terms_nm)) else rep(lrt_drop_term, length(terms_nm))
  lrt_chisq_col <- if (is.null(lrt_drop_term)) rep(NA_real_, length(terms_nm)) else ifelse(terms_nm == lrt_drop_term, lrt_term_chisq, NA_real_)
  lrt_df_col    <- if (is.null(lrt_drop_term)) rep(NA_real_, length(terms_nm)) else ifelse(terms_nm == lrt_drop_term, lrt_term_df, NA_real_)
  lrt_p_col     <- if (is.null(lrt_drop_term)) rep(NA_real_, length(terms_nm)) else ifelse(terms_nm == lrt_drop_term, lrt_term_p, NA_real_)

  coef_df <- data.frame(
    cohort             = cohort,
    cohort_role        = cohort_role,
    analysis_type      = analysis_type,
    model_id           = model_id,
    model_label        = model_label,
    endpoint           = endpoint,
    subgroup           = subgroup,
    adjustment         = adjustment,
    formula            = fml_str,
    n_complete         = n_complete,
    events             = events,
    epv                = round(epv, 2),
    OAZ2_var           = oaz2_col,
    OAZ2_mean_used     = oaz2_mean,
    OAZ2_sd_used       = oaz2_sd,
    term               = terms_nm,
    coef               = as.numeric(coef_mat[, "coef"]),
    se_coef            = as.numeric(coef_mat[, "se(coef)"]),
    HR                 = as.numeric(conf_mat[, "exp(coef)"]),
    CI95_lower         = as.numeric(conf_mat[, "lower .95"]),
    CI95_upper         = as.numeric(conf_mat[, "upper .95"]),
    z_stat             = as.numeric(coef_mat[, "z"]),
    p_wald             = as.numeric(coef_mat[, "Pr(>|z|)"]),
    LRT_drop_term      = lrt_drop_col,
    LRT_term_chisq     = lrt_chisq_col,
    LRT_term_df        = lrt_df_col,
    p_LRT_term         = lrt_p_col,
    model_concordance  = conc,
    model_LRT_stat     = lrt_stat,
    model_LRT_df       = lrt_df,
    model_LRT_p        = lrt_p,
    coxzph_term_chisq  = vapply(terms_nm, get_zph_val, numeric(1), col_nm = "chisq"),
    coxzph_term_df     = vapply(terms_nm, get_zph_val, numeric(1), col_nm = "df"),
    coxzph_term_p      = vapply(terms_nm, get_zph_val, numeric(1), col_nm = "p"),
    coxzph_OAZ2_p      = zph_oaz2_p,
    coxzph_global_p    = zph_global_p,
    convergence_warning = warn_str,
    notes              = notes,
    stringsAsFactors   = FALSE
  )

  zph_df <- if (!is.null(zph_tbl)) {
    data.frame(
      cohort             = cohort,
      model_id           = model_id,
      model_label        = model_label,
      endpoint           = endpoint,
      subgroup           = subgroup,
      n_complete         = n_complete,
      events             = events,
      OAZ2_var           = oaz2_col,
      OAZ2_mean_used     = oaz2_mean,
      OAZ2_sd_used       = oaz2_sd,
      zph_term           = rownames(zph_tbl),
      coxzph_chisq       = as.numeric(zph_tbl$chisq),
      coxzph_df          = as.numeric(zph_tbl$df),
      coxzph_p           = as.numeric(zph_tbl$p),
      coxzph_ph_flag_p05 = as.numeric(zph_tbl$p) < 0.05,
      convergence_warning = warn_str,
      notes              = notes,
      stringsAsFactors   = FALSE
    )
  } else {
    NULL
  }

  list(coef_df = coef_df, zph_df = zph_df, fit = fit)
}

# Time-interval Cox via survival::survSplit (standardizes OAZ2 BEFORE splitting!)
fit_survsplit_cox <- function(df, cohort, model_id, model_label, subgroup,
                              time_col, event_col, oaz2_col, covars = character(0),
                              cut_days = 1095.75, notes = "") {
  req_cols <- unique(c(time_col, event_col, oaz2_col, covars))
  sub <- df[complete.cases(df[, req_cols, drop = FALSE]), , drop = FALSE]
  n_complete <- nrow(sub)
  events_total <- sum(sub[[event_col]] == 1)

  # 1-SD Consistency Rule: compute patient-level mean/SD BEFORE survSplit
  oaz2_mean <- mean(sub[[oaz2_col]])
  oaz2_sd   <- sd(sub[[oaz2_col]])
  sub$OAZ2_z <- as.numeric(scale(sub[[oaz2_col]], center = TRUE, scale = TRUE))

  sp_fml <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ."))
  sp <- survSplit(sp_fml, data = sub, cut = cut_days, episode = "tgroup")

  cov_str <- if (length(covars) > 0) paste(" +", paste(covars, collapse = " + ")) else ""

  # Joint model with time-interval interaction + LRT vs constant OAZ2_z (same strata(tgroup))
  fml_const <- as.formula(paste0("Surv(tstart, ", time_col, ", ", event_col, ") ~ OAZ2_z + strata(tgroup)", cov_str))
  fml_tv    <- as.formula(paste0("Surv(tstart, ", time_col, ", ", event_col, ") ~ OAZ2_z:strata(tgroup)", cov_str))
  fit_const <- coxph(fml_const, data = sp)
  fit_tv    <- coxph(fml_tv, data = sp)
  aov_tv    <- anova(fit_const, fit_tv, test = "Chisq")
  p_tv_lrt  <- as.numeric(aov_tv[2, "Pr(>|Chi|)"])

  out_rows <- list()

  # Emit joint interval terms + separate tgroup=1 (0-3y) and tgroup=2 (>3y) models
  sm_tv <- summary(fit_tv)
  for (tn in rownames(sm_tv$coefficients)) {
    is_tg1 <- grepl("tgroup=1", tn)
    is_tg2 <- grepl("tgroup=2", tn)
    int_n <- if (is_tg1) sum(sp$tgroup == 1) else if (is_tg2) sum(sp$tgroup == 2) else nrow(sp)
    int_e <- if (is_tg1) sum(sp$tgroup == 1 & sp[[event_col]] == 1) else if (is_tg2) sum(sp$tgroup == 2 & sp[[event_col]] == 1) else events_total
    out_rows[[length(out_rows) + 1]] <- data.frame(
      section = "TARGET_TimeInterval_survSplit",
      cohort = cohort,
      model_id = paste0(model_id, "_joint"),
      model_label = paste0(model_label, " [Joint survSplit cut=", cut_days, "d]"),
      endpoint = "OS",
      subgroup = subgroup,
      adjustment = ifelse(length(covars) > 0, paste(covars, collapse = "+"), "Unadjusted"),
      formula = deparse1(fml_tv),
      n_complete = n_complete,
      events = events_total,
      n_interval_rows = int_n,
      events_interval = int_e,
      OAZ2_var = oaz2_col,
      OAZ2_mean_used = oaz2_mean,
      OAZ2_sd_used = oaz2_sd,
      term = tn,
      coef = as.numeric(sm_tv$coefficients[tn, "coef"]),
      se_coef = as.numeric(sm_tv$coefficients[tn, "se(coef)"]),
      HR = as.numeric(sm_tv$conf.int[tn, "exp(coef)"]),
      CI95_lower = as.numeric(sm_tv$conf.int[tn, "lower .95"]),
      CI95_upper = as.numeric(sm_tv$conf.int[tn, "upper .95"]),
      z_stat = as.numeric(sm_tv$coefficients[tn, "z"]),
      p_wald = as.numeric(sm_tv$coefficients[tn, "Pr(>|z|)"]),
      p_LRT_term = p_tv_lrt,
      coxzph_term_p = NA_real_,
      coxzph_OAZ2_p = NA_real_,
      coxzph_global_p = NA_real_,
      convergence_warning = "none",
      notes = paste0(notes, "; LRT(OAZ2_z:tgroup vs constant OAZ2_z) p=", signif(p_tv_lrt, 4)),
      stringsAsFactors = FALSE
    )
  }

  for (tg in c(1L, 2L)) {
    tg_lbl <- if (tg == 1L) "0-3yr (<=1095.75d)" else ">3yr (>1095.75d)"
    sp_sub <- sp[sp$tgroup == tg, , drop = FALSE]
    fml_sub <- as.formula(paste0("Surv(tstart, ", time_col, ", ", event_col, ") ~ OAZ2_z", cov_str))
    sub_warns <- character(0)
    fit_sub <- withCallingHandlers(
      coxph(fml_sub, data = sp_sub),
      warning = function(w) {
        sub_warns <<- c(sub_warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    sub_warn_str <- paste(unique(trimws(sub_warns)), collapse = " | ")
    if (!nzchar(sub_warn_str)) sub_warn_str <- "none"
    sm_sub  <- summary(fit_sub)
    zph_sub <- tryCatch(suppressWarnings(cox.zph(fit_sub)$table), error = function(e) NULL)
    z_glob  <- if (!is.null(zph_sub) && "GLOBAL" %in% rownames(zph_sub)) zph_sub["GLOBAL", "p"] else NA_real_
    z_oaz2  <- if (!is.null(zph_sub) && "OAZ2_z" %in% rownames(zph_sub)) zph_sub["OAZ2_z", "p"] else NA_real_

    for (tn in rownames(sm_sub$coefficients)) {
      z_tp <- if (!is.null(zph_sub) && tn %in% rownames(zph_sub)) zph_sub[tn, "p"] else NA_real_
      out_rows[[length(out_rows) + 1]] <- data.frame(
        section = "TARGET_TimeInterval_survSplit",
        cohort = cohort,
        model_id = paste0(model_id, "_tg", tg),
        model_label = paste0(model_label, " [Separate ", tg_lbl, "]"),
        endpoint = "OS",
        subgroup = paste0(subgroup, " [", tg_lbl, "]"),
        adjustment = ifelse(length(covars) > 0, paste(covars, collapse = "+"), "Unadjusted"),
        formula = deparse1(fml_sub),
        n_complete = n_complete,
        events = events_total,
        n_interval_rows = nrow(sp_sub),
        events_interval = sum(sp_sub[[event_col]] == 1),
        OAZ2_var = oaz2_col,
        OAZ2_mean_used = oaz2_mean,
        OAZ2_sd_used = oaz2_sd,
        term = tn,
        coef = as.numeric(sm_sub$coefficients[tn, "coef"]),
        se_coef = as.numeric(sm_sub$coefficients[tn, "se(coef)"]),
        HR = as.numeric(sm_sub$conf.int[tn, "exp(coef)"]),
        CI95_lower = as.numeric(sm_sub$conf.int[tn, "lower .95"]),
        CI95_upper = as.numeric(sm_sub$conf.int[tn, "upper .95"]),
        z_stat = as.numeric(sm_sub$coefficients[tn, "z"]),
        p_wald = as.numeric(sm_sub$coefficients[tn, "Pr(>|z|)"]),
        p_LRT_term = NA_real_,
        coxzph_term_p = z_tp,
        coxzph_OAZ2_p = z_oaz2,
        coxzph_global_p = z_glob,
        convergence_warning = sub_warn_str,
        notes = paste0(notes, "; patient-level SD used before survSplit; interval=", tg_lbl),
        stringsAsFactors = FALSE
      )
    }
  }

  bind_rows(out_rows)
}

# ------------------------------------------------------------------------------
# 3. Primary Cox Models -> Table4_Cox_interaction_and_stratified.csv
# ------------------------------------------------------------------------------
t4_list  <- list()
zph_list <- list()

add_primary_model <- function(...) {
  res <- fit_cox_standard(...)
  t4_list[[length(t4_list) + 1]]  <<- res$coef_df
  if (!is.null(res$zph_df)) zph_list[[length(zph_list) + 1]] <<- res$zph_df
  invisible(res)
}

# --- SEQC (Discovery, GSE62564, n=498) ---
add_primary_model(
  df = seqc, cohort = "SEQC", cohort_role = "Discovery (GSE62564 RNA-seq)",
  analysis_type = "Overall_Interaction", model_id = "SEQC_Overall_Interaction_Adj",
  model_label = "SEQC Overall Interaction (Age18 + Stage4 adjusted)",
  endpoint = "OS", subgroup = "Overall", adjustment = "Age18+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA + Age18 + Stage4", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Primary Discovery interaction model; MNA & Age18 show PH departure (see PH-absorbed strata model in SuppTable)"
)
add_primary_model(
  df = seqc, cohort = "SEQC", cohort_role = "Discovery (GSE62564 RNA-seq)",
  analysis_type = "Overall_Interaction", model_id = "SEQC_Overall_Interaction_Unadj",
  model_label = "SEQC Overall Interaction (Unadjusted)",
  endpoint = "OS", subgroup = "Overall", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Unadjusted interaction check"
)
add_primary_model(
  df = seqc, cohort = "SEQC", cohort_role = "Discovery (GSE62564 RNA-seq)",
  analysis_type = "Overall_Marginal", model_id = "SEQC_Overall_Marginal_Adj",
  model_label = "SEQC Overall Marginal (Age18 + Stage4 adjusted)",
  endpoint = "OS", subgroup = "Overall", adjustment = "Age18+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age18 + Stage4",
  notes = "All 498 patients including 5 with missing MNA"
)
add_primary_model(
  df = seqc, cohort = "SEQC", cohort_role = "Discovery (GSE62564 RNA-seq)",
  analysis_type = "Overall_Marginal", model_id = "SEQC_Overall_Marginal_Unadj",
  model_label = "SEQC Overall Marginal (Unadjusted)",
  endpoint = "OS", subgroup = "Overall", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "All 498 patients including 5 with missing MNA; unadjusted overall OS"
)
add_primary_model(
  df = subset(seqc, MNA == 0), cohort = "SEQC", cohort_role = "Discovery (GSE62564 RNA-seq)",
  analysis_type = "Stratified_nonMNA", model_id = "SEQC_nonMNA_Adj",
  model_label = "SEQC non-MNA (Age18 + Stage4 adjusted)",
  endpoint = "OS", subgroup = "non-MNA", adjustment = "Age18+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age18 + Stage4",
  notes = "Primary non-MNA stratum; PH satisfied (global p=0.39)"
)
add_primary_model(
  df = subset(seqc, MNA == 0), cohort = "SEQC", cohort_role = "Discovery (GSE62564 RNA-seq)",
  analysis_type = "Stratified_nonMNA", model_id = "SEQC_nonMNA_Unadj",
  model_label = "SEQC non-MNA (Unadjusted)",
  endpoint = "OS", subgroup = "non-MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "Unadjusted non-MNA stratum"
)
add_primary_model(
  df = subset(seqc, MNA == 1), cohort = "SEQC", cohort_role = "Discovery (GSE62564 RNA-seq)",
  analysis_type = "Stratified_MNA", model_id = "SEQC_MNA_Adj",
  model_label = "SEQC MNA (Age18 + Stage4 adjusted)",
  endpoint = "OS", subgroup = "MNA", adjustment = "Age18+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age18 + Stage4",
  notes = "Contrast MNA stratum; OAZ2_z PH p=0.044 (time-split in SuppTable)"
)
add_primary_model(
  df = subset(seqc, MNA == 1), cohort = "SEQC", cohort_role = "Discovery (GSE62564 RNA-seq)",
  analysis_type = "Stratified_MNA", model_id = "SEQC_MNA_Unadj",
  model_label = "SEQC MNA (Unadjusted)",
  endpoint = "OS", subgroup = "MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "Unadjusted contrast MNA stratum"
)

# --- TARGET (External Validation #1, n=249) ---
add_primary_model(
  df = targ, cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Overall_Interaction", model_id = "TARGET_Overall_Interaction_Age18_Stage4",
  model_label = "TARGET Overall Interaction (Age18 + Stage4)",
  endpoint = "OS", subgroup = "Overall", adjustment = "Age18+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA + Age18 + Stage4", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Stage4=0 has 0/31 OS events causing quasi-complete separation on Stage4; see strata(Stage4) & Age_continuous models"
)
add_primary_model(
  df = targ, cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Overall_Interaction", model_id = "TARGET_Overall_Interaction_AgeCont_strataStage4",
  model_label = "TARGET Overall Interaction (Age_continuous + strata(Stage4))",
  endpoint = "OS", subgroup = "Overall", adjustment = "Age_continuous+strata(Stage4)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA + Age_continuous + strata(Stage4)", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Preferred converged adjusted interaction model: absorbs Stage4=0 (0 events) into strata"
)
add_primary_model(
  df = targ, cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Overall_Interaction", model_id = "TARGET_Overall_Interaction_AgeCont",
  model_label = "TARGET Overall Interaction (Age_continuous only)",
  endpoint = "OS", subgroup = "Overall", adjustment = "Age_continuous",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA + Age_continuous", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Converged interaction model without separated Stage4 term"
)
add_primary_model(
  df = targ, cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Overall_Interaction", model_id = "TARGET_Overall_Interaction_Unadj",
  model_label = "TARGET Overall Interaction (Unadjusted)",
  endpoint = "OS", subgroup = "Overall", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Unadjusted interaction check"
)
add_primary_model(
  df = targ, cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Overall_Marginal", model_id = "TARGET_Overall_Marginal_Unadj",
  model_label = "TARGET Overall Marginal (Unadjusted)",
  endpoint = "OS", subgroup = "Overall", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "All 247 TARGET cases with non-missing OS"
)
add_primary_model(
  df = targ, cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Overall_Marginal", model_id = "TARGET_Overall_Marginal_AgeCont_strataStage4",
  model_label = "TARGET Overall Marginal (Age_continuous + strata(Stage4))",
  endpoint = "OS", subgroup = "Overall", adjustment = "Age_continuous+strata(Stage4)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous + strata(Stage4)",
  notes = "All 247 TARGET cases with non-missing OS"
)
add_primary_model(
  df = subset(targ, MNA == 0), cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Stratified_nonMNA", model_id = "TARGET_nonMNA_Unadj",
  model_label = "TARGET non-MNA (Unadjusted)",
  endpoint = "OS", subgroup = "non-MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "All non-MNA TARGET cases (n=175, 95 events)"
)
add_primary_model(
  df = subset(targ, MNA == 0), cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Stratified_nonMNA", model_id = "TARGET_nonMNA_AgeCont",
  model_label = "TARGET non-MNA (Age_continuous adjusted)",
  endpoint = "OS", subgroup = "non-MNA", adjustment = "Age_continuous",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous",
  notes = "Converged Age_continuous-adjusted non-MNA model (Stage4=0 has 0/30 events)"
)
add_primary_model(
  df = subset(targ, MNA == 0), cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Stratified_nonMNA", model_id = "TARGET_nonMNA_AgeCont_strataStage4",
  model_label = "TARGET non-MNA (Age_continuous + strata(Stage4))",
  endpoint = "OS", subgroup = "non-MNA", adjustment = "Age_continuous+strata(Stage4)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous + strata(Stage4)",
  notes = "Absorbs Stage4=0 (0/30 events) into strata"
)
add_primary_model(
  df = subset(targ, MNA == 0), cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Stratified_nonMNA", model_id = "TARGET_nonMNA_Age18_Stage4",
  model_label = "TARGET non-MNA (Age18 + Stage4)",
  endpoint = "OS", subgroup = "non-MNA", adjustment = "Age18+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age18 + Stage4",
  notes = "Explicitly exhibits quasi-complete separation on Age18 & Stage4 (0/30 events in Stage4=0, 0/29 in Age18=0)"
)
add_primary_model(
  df = subset(targ, MNA == 0 & COG_risk_group == "high_risk"), cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Stratified_COG_HR_nonMNA", model_id = "TARGET_COG_HR_nonMNA_Unadj",
  model_label = "TARGET COG High-Risk non-MNA (Unadjusted)",
  endpoint = "OS", subgroup = "COG_HR_non-MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "Stage4=1 is 100% (145/145); Age18=1 is 99.3% (144/145)"
)
add_primary_model(
  df = subset(targ, MNA == 0 & COG_risk_group == "high_risk"), cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Stratified_COG_HR_nonMNA", model_id = "TARGET_COG_HR_nonMNA_AgeCont",
  model_label = "TARGET COG High-Risk non-MNA (Age_continuous adjusted)",
  endpoint = "OS", subgroup = "COG_HR_non-MNA", adjustment = "Age_continuous",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous",
  notes = "Stage4=1 is 100% (145/145) & Age18=1 is 99.3% (144/145), so Age_continuous is used"
)
add_primary_model(
  df = subset(targ, MNA == 1), cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Stratified_MNA", model_id = "TARGET_MNA_Unadj",
  model_label = "TARGET MNA (Unadjusted)",
  endpoint = "OS", subgroup = "MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "Contrast MNA stratum (n=68, 42 events); Stage4=1 is 67/68 (98.5%) causing quasi-complete separation if included"
)
add_primary_model(
  df = subset(targ, MNA == 1), cohort = "TARGET", cohort_role = "Validation #1 (TARGET HuEx)",
  analysis_type = "Stratified_MNA", model_id = "TARGET_MNA_AgeCont",
  model_label = "TARGET MNA (Age_continuous adjusted)",
  endpoint = "OS", subgroup = "MNA", adjustment = "Age_continuous",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous",
  notes = "Stage4 omitted (67/68 = 98.5% Stage4 -> quasi-complete separation); Age18 is 65/68 = 95.6%"
)

# --- Versteeg (External Validation #2, GSE16476, n=88, strict all-cause OS = 33 events) ---
add_primary_model(
  df = ver, cohort = "Versteeg", cohort_role = "Validation #2 (Versteeg GPL570)",
  analysis_type = "Overall_Interaction", model_id = "Versteeg_Overall_Interaction_Adj",
  model_label = "Versteeg Overall Interaction (Age_gt_1y + Stage4 adjusted)",
  endpoint = "OS_allcause", subgroup = "Overall", adjustment = "Age_gt_1y+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA + Age_gt_1y + Stage4", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Uses Age_gt_1y (>1y cutoff vs >=18m in SEQC/TARGET); strict all-cause OS (33 events)"
)
add_primary_model(
  df = ver, cohort = "Versteeg", cohort_role = "Validation #2 (Versteeg GPL570)",
  analysis_type = "Overall_Interaction", model_id = "Versteeg_Overall_Interaction_Unadj",
  model_label = "Versteeg Overall Interaction (Unadjusted)",
  endpoint = "OS_allcause", subgroup = "Overall", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Unadjusted Versteeg interaction model"
)
add_primary_model(
  df = ver, cohort = "Versteeg", cohort_role = "Validation #2 (Versteeg GPL570)",
  analysis_type = "Overall_Marginal", model_id = "Versteeg_Overall_Marginal_Adj",
  model_label = "Versteeg Overall Marginal (Age_gt_1y + Stage4 adjusted)",
  endpoint = "OS_allcause", subgroup = "Overall", adjustment = "Age_gt_1y+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_gt_1y + Stage4",
  notes = "Uses Age_gt_1y (>1y cutoff)"
)
add_primary_model(
  df = ver, cohort = "Versteeg", cohort_role = "Validation #2 (Versteeg GPL570)",
  analysis_type = "Overall_Marginal", model_id = "Versteeg_Overall_Marginal_Unadj",
  model_label = "Versteeg Overall Marginal (Unadjusted)",
  endpoint = "OS_allcause", subgroup = "Overall", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "Unadjusted Versteeg overall"
)
add_primary_model(
  df = subset(ver, MNA == 0), cohort = "Versteeg", cohort_role = "Validation #2 (Versteeg GPL570)",
  analysis_type = "Stratified_nonMNA", model_id = "Versteeg_nonMNA_Adj",
  model_label = "Versteeg non-MNA (Age_gt_1y + Stage4 adjusted)",
  endpoint = "OS_allcause", subgroup = "non-MNA", adjustment = "Age_gt_1y+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_gt_1y + Stage4",
  notes = "EPV = 19/3 = 6.33 (<10); uses Age_gt_1y (>1y cutoff); Age_gt_1y & Stage4 violate PH (see PH-absorbed strata model in SuppTable)"
)
add_primary_model(
  df = subset(ver, MNA == 0), cohort = "Versteeg", cohort_role = "Validation #2 (Versteeg GPL570)",
  analysis_type = "Stratified_nonMNA", model_id = "Versteeg_nonMNA_Unadj",
  model_label = "Versteeg non-MNA (Unadjusted)",
  endpoint = "OS_allcause", subgroup = "non-MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "Unadjusted non-MNA stratum (n=72, 19 events)"
)
add_primary_model(
  df = subset(ver, MNA == 1), cohort = "Versteeg", cohort_role = "Validation #2 (Versteeg GPL570)",
  analysis_type = "Stratified_MNA", model_id = "Versteeg_MNA_Unadj",
  model_label = "Versteeg MNA (Unadjusted ONLY; Age_gt_1y=100%)",
  endpoint = "OS_allcause", subgroup = "MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "Univariate OAZ2_z ONLY: Age_gt_1y is 100% (16/16) and Stage4 is 93.8% (15/16)"
)

table4_df <- bind_rows(t4_list)
write.csv(table4_df, file.path(tab_dir, "Table4_Cox_interaction_and_stratified.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Sensitivity Cox Models & Full cox.zph() -> SuppTable_Cox_PH_and_sensitivity.csv
# ------------------------------------------------------------------------------
supp_rows <- list()

add_supp_model <- function(section, ...) {
  res <- fit_cox_standard(...)
  df <- res$coef_df
  df$section <- section
  df$n_interval_rows <- df$n_complete
  df$events_interval <- df$events
  supp_rows[[length(supp_rows) + 1]] <<- df[, c(
    "section", "cohort", "model_id", "model_label", "endpoint", "subgroup",
    "adjustment", "formula", "n_complete", "events", "n_interval_rows", "events_interval",
    "OAZ2_var", "OAZ2_mean_used", "OAZ2_sd_used",
    "term", "coef", "se_coef", "HR", "CI95_lower", "CI95_upper", "z_stat", "p_wald",
    "p_LRT_term", "coxzph_term_p", "coxzph_OAZ2_p", "coxzph_global_p",
    "convergence_warning", "notes"
  )]
  if (!is.null(res$zph_df)) zph_list[[length(zph_list) + 1]] <<- res$zph_df
  invisible(res)
}

# 4a. PH-absorbed stratified Cox models
add_supp_model(
  section = "PH_Absorbed_Strata",
  df = seqc, cohort = "SEQC", cohort_role = "Discovery",
  analysis_type = "PH_Absorbed_Strata", model_id = "SEQC_Overall_Interaction_strataAge18MNA",
  model_label = "SEQC Overall Interaction PH-absorbed strata(Age18, MNA)",
  endpoint = "OS", subgroup = "Overall", adjustment = "Stage4+strata(Age18,MNA)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + OAZ2_z:MNA + Stage4 + strata(Age18, MNA)",
  lrt_drop_term = "OAZ2_z:MNA",
  notes = "Absorbs non-PH Age18 & MNA baseline hazards; GLOBAL cox.zph becomes non-significant (p=0.34)"
)
add_supp_model(
  section = "PH_Absorbed_Strata",
  df = subset(seqc, MNA == 0), cohort = "SEQC", cohort_role = "Discovery",
  analysis_type = "PH_Absorbed_Strata", model_id = "SEQC_nonMNA_strataAge18",
  model_label = "SEQC non-MNA strata(Age18) + Stage4",
  endpoint = "OS", subgroup = "non-MNA", adjustment = "Stage4+strata(Age18)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Stage4 + strata(Age18)",
  notes = "Strata sensitivity for Age18"
)
add_supp_model(
  section = "PH_Absorbed_Strata",
  df = subset(seqc, MNA == 1), cohort = "SEQC", cohort_role = "Discovery",
  analysis_type = "PH_Absorbed_Strata", model_id = "SEQC_MNA_strataAge18_Stage4",
  model_label = "SEQC MNA strata(Age18, Stage4)",
  endpoint = "OS", subgroup = "MNA", adjustment = "strata(Age18,Stage4)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + strata(Age18, Stage4)",
  notes = "Strata sensitivity for SEQC MNA"
)
add_supp_model(
  section = "PH_Absorbed_Strata",
  df = targ, cohort = "TARGET", cohort_role = "Validation #1",
  analysis_type = "PH_Absorbed_Strata", model_id = "TARGET_Overall_Interaction_strataMNA_Stage4",
  model_label = "TARGET Overall Interaction strata(MNA, Stage4) + Age_continuous",
  endpoint = "OS", subgroup = "Overall", adjustment = "Age_continuous+strata(MNA,Stage4)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + OAZ2_z:MNA + Age_continuous + strata(MNA, Stage4)",
  lrt_drop_term = "OAZ2_z:MNA",
  notes = "Absorbs non-PH MNA & separated Stage4 baseline hazards"
)
add_supp_model(
  section = "PH_Absorbed_Strata",
  df = ver, cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "PH_Absorbed_Strata", model_id = "Versteeg_Overall_Interaction_strataAge_Stage4",
  model_label = "Versteeg Overall Interaction strata(Age_gt_1y, Stage4) + MNA",
  endpoint = "OS_allcause", subgroup = "Overall", adjustment = "MNA+strata(Age_gt_1y,Stage4)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA + strata(Age_gt_1y, Stage4)",
  lrt_drop_term = "OAZ2_z:MNA",
  notes = "Absorbs non-PH Age_gt_1y & Stage4 baseline hazards"
)
add_supp_model(
  section = "PH_Absorbed_Strata",
  df = subset(ver, MNA == 0), cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "PH_Absorbed_Strata", model_id = "Versteeg_nonMNA_strataAge_Stage4",
  model_label = "Versteeg non-MNA strata(Age_gt_1y, Stage4)",
  endpoint = "OS_allcause", subgroup = "non-MNA", adjustment = "strata(Age_gt_1y,Stage4)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + strata(Age_gt_1y, Stage4)",
  notes = "Absorbs non-PH Age_gt_1y & Stage4 (global cox.zph resolved)"
)

# 4b. TARGET time-interval Cox (0-3y vs >3y via survSplit cut=1095.75)
supp_rows[[length(supp_rows) + 1]] <- fit_survsplit_cox(
  df = subset(targ, MNA == 0 & COG_risk_group == "high_risk"),
  cohort = "TARGET", model_id = "TARGET_COG_HR_nonMNA_survSplit_AgeCont",
  model_label = "TARGET COG HR non-MNA (Age_continuous)",
  subgroup = "COG_HR_non-MNA", time_col = "OS_days", event_col = "OS_event",
  oaz2_col = "OAZ2", covars = "Age_continuous", cut_days = 1095.75,
  notes = "Time-interval Cox 0-3y vs >3y"
)
supp_rows[[length(supp_rows) + 1]] <- fit_survsplit_cox(
  df = subset(targ, MNA == 0 & COG_risk_group == "high_risk"),
  cohort = "TARGET", model_id = "TARGET_COG_HR_nonMNA_survSplit_Unadj",
  model_label = "TARGET COG HR non-MNA (Unadjusted)",
  subgroup = "COG_HR_non-MNA", time_col = "OS_days", event_col = "OS_event",
  oaz2_col = "OAZ2", covars = character(0), cut_days = 1095.75,
  notes = "Time-interval Cox 0-3y vs >3y (unadjusted)"
)
supp_rows[[length(supp_rows) + 1]] <- fit_survsplit_cox(
  df = subset(targ, MNA == 0),
  cohort = "TARGET", model_id = "TARGET_nonMNA_survSplit_AgeCont",
  model_label = "TARGET all non-MNA (Age_continuous)",
  subgroup = "non-MNA", time_col = "OS_days", event_col = "OS_event",
  oaz2_col = "OAZ2", covars = "Age_continuous", cut_days = 1095.75,
  notes = "Time-interval Cox 0-3y vs >3y"
)
supp_rows[[length(supp_rows) + 1]] <- fit_survsplit_cox(
  df = subset(targ, MNA == 0),
  cohort = "TARGET", model_id = "TARGET_nonMNA_survSplit_Unadj",
  model_label = "TARGET all non-MNA (Unadjusted)",
  subgroup = "non-MNA", time_col = "OS_days", event_col = "OS_event",
  oaz2_col = "OAZ2", covars = character(0), cut_days = 1095.75,
  notes = "Time-interval Cox 0-3y vs >3y (unadjusted)"
)
# Also include SEQC MNA survSplit check because SEQC MNA had OAZ2_z cox.zph p=0.044
sp_seqc_mna <- fit_survsplit_cox(
  df = subset(seqc, MNA == 1),
  cohort = "SEQC", model_id = "SEQC_MNA_survSplit_Adj",
  model_label = "SEQC MNA (Age18 + Stage4)",
  subgroup = "MNA", time_col = "OS_days", event_col = "OS_event",
  oaz2_col = "OAZ2", covars = c("Age18", "Stage4"), cut_days = 1095.75,
  notes = "Time-interval check because SEQC MNA OAZ2_z cox.zph p=0.044"
)
sp_seqc_mna$section <- "SEQC_MNA_TimeInterval_survSplit"
supp_rows[[length(supp_rows) + 1]] <- sp_seqc_mna

# 4c. TARGET EFS sensitivity
add_supp_model(
  section = "TARGET_EFS_Sensitivity",
  df = targ, cohort = "TARGET", cohort_role = "Validation #1",
  analysis_type = "EFS_Sensitivity", model_id = "TARGET_EFS_Overall_Interaction_AgeCont_strataStage4",
  model_label = "TARGET EFS Overall Interaction (Age_continuous + strata(Stage4))",
  endpoint = "EFS", subgroup = "Overall", adjustment = "Age_continuous+strata(Stage4)",
  time_col = "EFS_days", event_col = "EFS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA + Age_continuous + strata(Stage4)", lrt_drop_term = "OAZ2_z:MNA",
  notes = "EFS sensitivity using cBioPortal EFS_TIME/EFSCENS"
)
add_supp_model(
  section = "TARGET_EFS_Sensitivity",
  df = targ, cohort = "TARGET", cohort_role = "Validation #1",
  analysis_type = "EFS_Sensitivity", model_id = "TARGET_EFS_Overall_Interaction_Unadj",
  model_label = "TARGET EFS Overall Interaction (Unadjusted)",
  endpoint = "EFS", subgroup = "Overall", adjustment = "Unadjusted",
  time_col = "EFS_days", event_col = "EFS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA", lrt_drop_term = "OAZ2_z:MNA",
  notes = "EFS unadjusted interaction"
)
add_supp_model(
  section = "TARGET_EFS_Sensitivity",
  df = subset(targ, MNA == 0), cohort = "TARGET", cohort_role = "Validation #1",
  analysis_type = "EFS_Sensitivity", model_id = "TARGET_EFS_nonMNA_AgeCont",
  model_label = "TARGET EFS non-MNA (Age_continuous)",
  endpoint = "EFS", subgroup = "non-MNA", adjustment = "Age_continuous",
  time_col = "EFS_days", event_col = "EFS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous",
  notes = "EFS non-MNA"
)
add_supp_model(
  section = "TARGET_EFS_Sensitivity",
  df = subset(targ, MNA == 0), cohort = "TARGET", cohort_role = "Validation #1",
  analysis_type = "EFS_Sensitivity", model_id = "TARGET_EFS_nonMNA_Unadj",
  model_label = "TARGET EFS non-MNA (Unadjusted)",
  endpoint = "EFS", subgroup = "non-MNA", adjustment = "Unadjusted",
  time_col = "EFS_days", event_col = "EFS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "EFS non-MNA unadjusted"
)
add_supp_model(
  section = "TARGET_EFS_Sensitivity",
  df = subset(targ, MNA == 0 & COG_risk_group == "high_risk"), cohort = "TARGET", cohort_role = "Validation #1",
  analysis_type = "EFS_Sensitivity", model_id = "TARGET_EFS_COG_HR_nonMNA_AgeCont",
  model_label = "TARGET EFS COG HR non-MNA (Age_continuous)",
  endpoint = "EFS", subgroup = "COG_HR_non-MNA", adjustment = "Age_continuous",
  time_col = "EFS_days", event_col = "EFS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous",
  notes = "EFS COG HR non-MNA"
)
add_supp_model(
  section = "TARGET_EFS_Sensitivity",
  df = subset(targ, MNA == 0 & COG_risk_group == "high_risk"), cohort = "TARGET", cohort_role = "Validation #1",
  analysis_type = "EFS_Sensitivity", model_id = "TARGET_EFS_COG_HR_nonMNA_Unadj",
  model_label = "TARGET EFS COG HR non-MNA (Unadjusted)",
  endpoint = "EFS", subgroup = "COG_HR_non-MNA", adjustment = "Unadjusted",
  time_col = "EFS_days", event_col = "EFS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "EFS COG HR non-MNA unadjusted"
)
add_supp_model(
  section = "TARGET_EFS_Sensitivity",
  df = subset(targ, MNA == 1), cohort = "TARGET", cohort_role = "Validation #1",
  analysis_type = "EFS_Sensitivity", model_id = "TARGET_EFS_MNA_AgeCont",
  model_label = "TARGET EFS MNA (Age_continuous)",
  endpoint = "EFS", subgroup = "MNA", adjustment = "Age_continuous",
  time_col = "EFS_days", event_col = "EFS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous",
  notes = "EFS MNA"
)
add_supp_model(
  section = "TARGET_EFS_Sensitivity",
  df = subset(targ, MNA == 1), cohort = "TARGET", cohort_role = "Validation #1",
  analysis_type = "EFS_Sensitivity", model_id = "TARGET_EFS_MNA_Unadj",
  model_label = "TARGET EFS MNA (Unadjusted)",
  endpoint = "EFS", subgroup = "MNA", adjustment = "Unadjusted",
  time_col = "EFS_days", event_col = "EFS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "EFS MNA unadjusted"
)

# 4d. TARGET QC-clean sensitivity (excluding QC_sex_mismatch == TRUE: PAIPGU & PALFRE)
targ_qc <- subset(targ, !QC_sex_mismatch)
add_supp_model(
  section = "TARGET_QCclean_Sensitivity",
  df = targ_qc, cohort = "TARGET_QCclean", cohort_role = "Validation #1 (QC-clean n=247)",
  analysis_type = "QCclean_Sensitivity", model_id = "TARGET_QCclean_Overall_Interaction_AgeCont_strataStage4",
  model_label = "TARGET QC-clean Overall Interaction (Age_continuous + strata(Stage4))",
  endpoint = "OS", subgroup = "Overall_QCclean", adjustment = "Age_continuous+strata(Stage4)",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA + Age_continuous + strata(Stage4)", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Excludes 2 sex-mismatch arrays (PAIPGU, PALFRE)"
)
add_supp_model(
  section = "TARGET_QCclean_Sensitivity",
  df = targ_qc, cohort = "TARGET_QCclean", cohort_role = "Validation #1 (QC-clean n=247)",
  analysis_type = "QCclean_Sensitivity", model_id = "TARGET_QCclean_Overall_Interaction_Unadj",
  model_label = "TARGET QC-clean Overall Interaction (Unadjusted)",
  endpoint = "OS", subgroup = "Overall_QCclean", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA", lrt_drop_term = "OAZ2_z:MNA",
  notes = "Excludes 2 sex-mismatch arrays"
)
add_supp_model(
  section = "TARGET_QCclean_Sensitivity",
  df = subset(targ_qc, MNA == 0), cohort = "TARGET_QCclean", cohort_role = "Validation #1 (QC-clean n=247)",
  analysis_type = "QCclean_Sensitivity", model_id = "TARGET_QCclean_nonMNA_AgeCont",
  model_label = "TARGET QC-clean non-MNA (Age_continuous)",
  endpoint = "OS", subgroup = "non-MNA_QCclean", adjustment = "Age_continuous",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous",
  notes = "n=173, events=93 (excludes PAIPGU, PALFRE)"
)
add_supp_model(
  section = "TARGET_QCclean_Sensitivity",
  df = subset(targ_qc, MNA == 0), cohort = "TARGET_QCclean", cohort_role = "Validation #1 (QC-clean n=247)",
  analysis_type = "QCclean_Sensitivity", model_id = "TARGET_QCclean_nonMNA_Unadj",
  model_label = "TARGET QC-clean non-MNA (Unadjusted)",
  endpoint = "OS", subgroup = "non-MNA_QCclean", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "n=173, events=93"
)
add_supp_model(
  section = "TARGET_QCclean_Sensitivity",
  df = subset(targ_qc, MNA == 0 & COG_risk_group == "high_risk"), cohort = "TARGET_QCclean", cohort_role = "Validation #1 (QC-clean n=247)",
  analysis_type = "QCclean_Sensitivity", model_id = "TARGET_QCclean_COG_HR_nonMNA_AgeCont",
  model_label = "TARGET QC-clean COG HR non-MNA (Age_continuous)",
  endpoint = "OS", subgroup = "COG_HR_non-MNA_QCclean", adjustment = "Age_continuous",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_continuous",
  notes = "n=143, events=93 (excludes PAIPGU, PALFRE)"
)
add_supp_model(
  section = "TARGET_QCclean_Sensitivity",
  df = subset(targ_qc, MNA == 0 & COG_risk_group == "high_risk"), cohort = "TARGET_QCclean", cohort_role = "Validation #1 (QC-clean n=247)",
  analysis_type = "QCclean_Sensitivity", model_id = "TARGET_QCclean_COG_HR_nonMNA_Unadj",
  model_label = "TARGET QC-clean COG HR non-MNA (Unadjusted)",
  endpoint = "OS", subgroup = "COG_HR_non-MNA_QCclean", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "n=143, events=93"
)

# 4e. TARGET R2-reporter sensitivity (optional; requires legacy OAZ2_log2_R2_ref)
if ("OAZ2_log2_R2_ref" %in% names(targ) && sum(!is.na(targ$OAZ2_log2_R2_ref)) >= 10L) {
  add_supp_model(
    section = "TARGET_R2_Reporter_Sensitivity",
    df = targ, cohort = "TARGET", cohort_role = "Validation #1",
    analysis_type = "R2_Reporter_Sensitivity", model_id = "TARGET_R2ref_Overall_Interaction_AgeCont_strataStage4",
    model_label = "TARGET R2-ref OAZ2 Overall Interaction (Age_continuous + strata(Stage4))",
    endpoint = "OS", subgroup = "Overall", adjustment = "Age_continuous+strata(Stage4)",
    time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2_log2_R2_ref",
    rhs_str = "OAZ2_z * MNA + Age_continuous + strata(Stage4)", lrt_drop_term = "OAZ2_z:MNA",
    notes = "Uses OAZ2_log2_R2_ref (R2 probe-level reference)"
  )
  add_supp_model(
    section = "TARGET_R2_Reporter_Sensitivity",
    df = subset(targ, MNA == 0), cohort = "TARGET", cohort_role = "Validation #1",
    analysis_type = "R2_Reporter_Sensitivity", model_id = "TARGET_R2ref_nonMNA_AgeCont",
    model_label = "TARGET R2-ref OAZ2 non-MNA (Age_continuous)",
    endpoint = "OS", subgroup = "non-MNA", adjustment = "Age_continuous",
    time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2_log2_R2_ref",
    rhs_str = "OAZ2_z + Age_continuous",
    notes = "Uses OAZ2_log2_R2_ref"
  )
  add_supp_model(
    section = "TARGET_R2_Reporter_Sensitivity",
    df = subset(targ, MNA == 0 & COG_risk_group == "high_risk"), cohort = "TARGET", cohort_role = "Validation #1",
    analysis_type = "R2_Reporter_Sensitivity", model_id = "TARGET_R2ref_COG_HR_nonMNA_AgeCont",
    model_label = "TARGET R2-ref OAZ2 COG HR non-MNA (Age_continuous)",
    endpoint = "OS", subgroup = "COG_HR_non-MNA", adjustment = "Age_continuous",
    time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2_log2_R2_ref",
    rhs_str = "OAZ2_z + Age_continuous",
    notes = "Uses OAZ2_log2_R2_ref"
  )
  add_supp_model(
    section = "TARGET_R2_Reporter_Sensitivity",
    df = subset(targ, MNA == 1), cohort = "TARGET", cohort_role = "Validation #1",
    analysis_type = "R2_Reporter_Sensitivity", model_id = "TARGET_R2ref_MNA_AgeCont",
    model_label = "TARGET R2-ref OAZ2 MNA (Age_continuous)",
    endpoint = "OS", subgroup = "MNA", adjustment = "Age_continuous",
    time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2_log2_R2_ref",
    rhs_str = "OAZ2_z + Age_continuous",
    notes = "Uses OAZ2_log2_R2_ref"
  )
}

# 4f. Versteeg R2 NTI endpoint sensitivity (OS_event_R2_NTI, 30 events)
add_supp_model(
  section = "Versteeg_R2_NTI_Endpoint",
  df = ver, cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "R2_NTI_Endpoint", model_id = "Versteeg_NTI_Overall_Interaction_Adj",
  model_label = "Versteeg R2 NTI Overall Interaction (Age_gt_1y + Stage4)",
  endpoint = "OS_R2_NTI", subgroup = "Overall", adjustment = "Age_gt_1y+Stage4",
  time_col = "OS_days", event_col = "OS_event_R2_NTI", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA + Age_gt_1y + Stage4", lrt_drop_term = "OAZ2_z:MNA",
  notes = "R2 NTI endpoint (30 tumor-related events; excludes 3 toxic deaths)"
)
add_supp_model(
  section = "Versteeg_R2_NTI_Endpoint",
  df = ver, cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "R2_NTI_Endpoint", model_id = "Versteeg_NTI_Overall_Interaction_Unadj",
  model_label = "Versteeg R2 NTI Overall Interaction (Unadjusted)",
  endpoint = "OS_R2_NTI", subgroup = "Overall", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event_R2_NTI", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z * MNA", lrt_drop_term = "OAZ2_z:MNA",
  notes = "R2 NTI endpoint (30 events)"
)
add_supp_model(
  section = "Versteeg_R2_NTI_Endpoint",
  df = subset(ver, MNA == 0), cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "R2_NTI_Endpoint", model_id = "Versteeg_NTI_nonMNA_Adj",
  model_label = "Versteeg R2 NTI non-MNA (Age_gt_1y + Stage4)",
  endpoint = "OS_R2_NTI", subgroup = "non-MNA", adjustment = "Age_gt_1y+Stage4",
  time_col = "OS_days", event_col = "OS_event_R2_NTI", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z + Age_gt_1y + Stage4",
  notes = "R2 NTI endpoint (16 events in non-MNA; EPV=16/3=5.33)"
)
add_supp_model(
  section = "Versteeg_R2_NTI_Endpoint",
  df = subset(ver, MNA == 0), cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "R2_NTI_Endpoint", model_id = "Versteeg_NTI_nonMNA_Unadj",
  model_label = "Versteeg R2 NTI non-MNA (Unadjusted)",
  endpoint = "OS_R2_NTI", subgroup = "non-MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event_R2_NTI", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "R2 NTI endpoint (16 events in non-MNA)"
)
add_supp_model(
  section = "Versteeg_R2_NTI_Endpoint",
  df = subset(ver, MNA == 1), cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "R2_NTI_Endpoint", model_id = "Versteeg_NTI_MNA_Unadj",
  model_label = "Versteeg R2 NTI MNA (Unadjusted)",
  endpoint = "OS_R2_NTI", subgroup = "MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event_R2_NTI", oaz2_col = "OAZ2",
  rhs_str = "OAZ2_z",
  notes = "R2 NTI endpoint (14 events in MNA; identical to all-cause OS in MNA)"
)

# 4g. Versteeg OAZ2_all2_log2 probe-averaging sensitivity
add_supp_model(
  section = "Versteeg_OAZ2_all2_Sensitivity",
  df = ver, cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "Probe_Sensitivity", model_id = "Versteeg_all2_Overall_Interaction_Adj",
  model_label = "Versteeg OAZ2_all2_log2 Overall Interaction (Age_gt_1y + Stage4)",
  endpoint = "OS_allcause", subgroup = "Overall", adjustment = "Age_gt_1y+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2_all2_log2",
  rhs_str = "OAZ2_z * MNA + Age_gt_1y + Stage4", lrt_drop_term = "OAZ2_z:MNA",
  notes = "2-probe GPL570 log2 mean for OAZ2 on strict all-cause OS"
)
add_supp_model(
  section = "Versteeg_OAZ2_all2_Sensitivity",
  df = subset(ver, MNA == 0), cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "Probe_Sensitivity", model_id = "Versteeg_all2_nonMNA_Adj",
  model_label = "Versteeg OAZ2_all2_log2 non-MNA (Age_gt_1y + Stage4)",
  endpoint = "OS_allcause", subgroup = "non-MNA", adjustment = "Age_gt_1y+Stage4",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2_all2_log2",
  rhs_str = "OAZ2_z + Age_gt_1y + Stage4",
  notes = "2-probe GPL570 log2 mean for OAZ2 in non-MNA"
)
add_supp_model(
  section = "Versteeg_OAZ2_all2_Sensitivity",
  df = subset(ver, MNA == 0), cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "Probe_Sensitivity", model_id = "Versteeg_all2_nonMNA_Unadj",
  model_label = "Versteeg OAZ2_all2_log2 non-MNA (Unadjusted)",
  endpoint = "OS_allcause", subgroup = "non-MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2_all2_log2",
  rhs_str = "OAZ2_z",
  notes = "2-probe GPL570 log2 mean for OAZ2 in non-MNA (unadjusted)"
)
add_supp_model(
  section = "Versteeg_OAZ2_all2_Sensitivity",
  df = subset(ver, MNA == 1), cohort = "Versteeg", cohort_role = "Validation #2",
  analysis_type = "Probe_Sensitivity", model_id = "Versteeg_all2_MNA_Unadj",
  model_label = "Versteeg OAZ2_all2_log2 MNA (Unadjusted)",
  endpoint = "OS_allcause", subgroup = "MNA", adjustment = "Unadjusted",
  time_col = "OS_days", event_col = "OS_event", oaz2_col = "OAZ2_all2_log2",
  rhs_str = "OAZ2_z",
  notes = "2-probe GPL570 log2 mean for OAZ2 in MNA"
)

# 4h. Append full cox.zph() term-by-term diagnostics (including GLOBAL) for EVERY model
zph_all_df <- bind_rows(zph_list)
zph_formatted <- zph_all_df %>%
  mutate(
    section = "Full_coxzph_Diagnostics",
    adjustment = "cox.zph_diagnostic",
    formula = "cox.zph(fit)",
    n_interval_rows = n_complete,
    events_interval = events,
    term = zph_term,
    coef = NA_real_,
    se_coef = NA_real_,
    HR = NA_real_,
    CI95_lower = NA_real_,
    CI95_upper = NA_real_,
    z_stat = coxzph_chisq,
    p_wald = NA_real_,
    p_LRT_term = NA_real_,
    coxzph_term_p = coxzph_p,
    coxzph_OAZ2_p = NA_real_,
    coxzph_global_p = ifelse(zph_term == "GLOBAL", coxzph_p, NA_real_),
    notes = paste0("df=", coxzph_df, "; PH_flag(p<0.05)=", coxzph_ph_flag_p05, ifelse(nzchar(notes), paste0("; ", notes), ""))
  ) %>%
  select(
    section, cohort, model_id, model_label, endpoint, subgroup,
    adjustment, formula, n_complete, events, n_interval_rows, events_interval,
    OAZ2_var, OAZ2_mean_used, OAZ2_sd_used,
    term, coef, se_coef, HR, CI95_lower, CI95_upper, z_stat, p_wald,
    p_LRT_term, coxzph_term_p, coxzph_OAZ2_p, coxzph_global_p,
    convergence_warning, notes
  )

supp_df <- bind_rows(c(supp_rows, list(zph_formatted)))
write.csv(supp_df, file.path(tab_dir, "SuppTable_Cox_PH_and_sensitivity.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. Kaplan-Meier Summary & Risk Tables -> Table5_KM_summary.csv & Table5_KM_risktable_data.csv
# ------------------------------------------------------------------------------
km_specs <- list(
  list(cohort="SEQC",     subgroup="Overall",             endpoint="OS",          df=seqc,                                                   time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="SEQC",     subgroup="non-MNA",             endpoint="OS",          df=subset(seqc, MNA == 0),                                 time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="SEQC",     subgroup="MNA",                 endpoint="OS",          df=subset(seqc, MNA == 1),                                 time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="TARGET",   subgroup="Overall",             endpoint="OS",          df=targ,                                                   time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="TARGET",   subgroup="non-MNA",             endpoint="OS",          df=subset(targ, MNA == 0),                                 time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="TARGET",   subgroup="COG_HR_non-MNA",      endpoint="OS",          df=subset(targ, MNA == 0 & COG_risk_group == "high_risk"), time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="TARGET",   subgroup="MNA",                 endpoint="OS",          df=subset(targ, MNA == 1),                                 time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="TARGET",   subgroup="QCclean_COG_HR_nonMNA", endpoint="OS",        df=subset(targ, !QC_sex_mismatch & MNA == 0 & COG_risk_group == "high_risk"), time_col="OS_days", event_col="OS_event", oaz2_col="OAZ2"),
  list(cohort="Versteeg", subgroup="Overall",             endpoint="OS_allcause", df=ver,                                                    time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="Versteeg", subgroup="non-MNA",             endpoint="OS_allcause", df=subset(ver, MNA == 0),                                  time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="Versteeg", subgroup="MNA",                 endpoint="OS_allcause", df=subset(ver, MNA == 1),                                  time_col="OS_days", event_col="OS_event",        oaz2_col="OAZ2"),
  list(cohort="Versteeg", subgroup="Overall",             endpoint="OS_R2_NTI",   df=ver,                                                    time_col="OS_days", event_col="OS_event_R2_NTI", oaz2_col="OAZ2"),
  list(cohort="Versteeg", subgroup="non-MNA",             endpoint="OS_R2_NTI",   df=subset(ver, MNA == 0),                                  time_col="OS_days", event_col="OS_event_R2_NTI", oaz2_col="OAZ2"),
  list(cohort="Versteeg", subgroup="MNA",                 endpoint="OS_R2_NTI",   df=subset(ver, MNA == 1),                                  time_col="OS_days", event_col="OS_event_R2_NTI", oaz2_col="OAZ2")
)

year_ticks <- c(0, 2, 4, 6, 8, 10, 12, 14, 16, 18)
day_ticks  <- year_ticks * 365.25
t5_sum_list  <- list()
t5_risk_list <- list()

for (sp in km_specs) {
  sub <- sp$df[complete.cases(sp$df[, c(sp$time_col, sp$event_col, sp$oaz2_col)]), , drop = FALSE]
  med_val <- median(sub[[sp$oaz2_col]])
  n_ties  <- sum(sub[[sp$oaz2_col]] == med_val)
  max_fu  <- max(sub[[sp$time_col]])

  for (rule in c("ge_median", "gt_median")) {
    if (rule == "ge_median") {
      sub$KM_group <- ifelse(sub[[sp$oaz2_col]] >= med_val, "High", "Low")
    } else {
      sub$KM_group <- ifelse(sub[[sp$oaz2_col]] > med_val, "High", "Low")
    }
    sub$KM_group <- factor(sub$KM_group, levels = c("High", "Low"))

    fml_km <- as.formula(paste0("Surv(", sp$time_col, ", ", sp$event_col, ") ~ KM_group"))
    fit_km <- survfit(fml_km, data = sub)
    sd_km  <- survdiff(fml_km, data = sub)
    lr_chisq <- as.numeric(sd_km$chisq)
    lr_p     <- pchisq(lr_chisq, df = length(sd_km$n) - 1, lower.tail = FALSE)

    # 5-year survival
    t5_days <- 5 * 365.25
    sm5 <- summary(fit_km, times = t5_days, extend = TRUE)
    # Median survival table
    fit_tbl <- as.data.frame(summary(fit_km)$table)
    fit_tbl$strata_raw <- rownames(fit_tbl)

    for (grp_lvl in c("High", "Low")) {
      st_lbl <- paste0("KM_group=", grp_lvl)
      idx_tbl <- which(fit_tbl$strata_raw == st_lbl)
      idx_5   <- which(as.character(sm5$strata) == st_lbl)

      t5_surv <- if (length(idx_5) == 1) sm5$surv[idx_5] else NA_real_
      t5_lcl  <- if (length(idx_5) == 1) sm5$lower[idx_5] else NA_real_
      t5_ucl  <- if (length(idx_5) == 1) sm5$upper[idx_5] else NA_real_

      t5_sum_list[[length(t5_sum_list) + 1]] <- data.frame(
        cohort                   = sp$cohort,
        subgroup                 = sp$subgroup,
        endpoint                 = sp$endpoint,
        split_rule               = rule,
        OAZ2_var                 = sp$oaz2_col,
        median_cutoff            = med_val,
        n_at_median_tie          = n_ties,
        KM_group                 = grp_lvl,
        n_total_subgroup         = nrow(sub),
        events_total_subgroup    = sum(sub[[sp$event_col]] == 1),
        n_group                  = as.integer(fit_tbl[idx_tbl, "records"]),
        events_group             = as.integer(fit_tbl[idx_tbl, "events"]),
        OS_5yr_surv              = t5_surv,
        OS_5yr_CI95_lower        = t5_lcl,
        OS_5yr_CI95_upper        = t5_ucl,
        OS_5yr_extrapolated      = max_fu < t5_days,
        median_survival_days     = as.numeric(fit_tbl[idx_tbl, "median"]),
        median_survival_years    = as.numeric(fit_tbl[idx_tbl, "median"]) / 365.25,
        median_surv_CI95_lower_d = as.numeric(fit_tbl[idx_tbl, "0.95LCL"]),
        median_surv_CI95_upper_d = as.numeric(fit_tbl[idx_tbl, "0.95UCL"]),
        logrank_chisq            = lr_chisq,
        logrank_p                = lr_p,
        max_followup_days        = max_fu,
        max_followup_years       = max_fu / 365.25,
        stringsAsFactors         = FALSE
      )
    }

    # Risk table across unified ticks
    sm_ticks <- summary(fit_km, times = day_ticks, extend = TRUE)
    for (k in seq_along(sm_ticks$time)) {
      grp_clean <- sub("^KM_group=", "", as.character(sm_ticks$strata[k]))
      yr_val <- sm_ticks$time[k] / 365.25
      t5_risk_list[[length(t5_risk_list) + 1]] <- data.frame(
        cohort          = sp$cohort,
        subgroup        = sp$subgroup,
        endpoint        = sp$endpoint,
        split_rule      = rule,
        KM_group        = grp_clean,
        year_tick       = yr_val,
        time_days       = sm_ticks$time[k],
        n_risk          = as.integer(sm_ticks$n.risk[k]),
        n_event_interval = as.integer(sm_ticks$n.event[k]),
        n_censor_interval = as.integer(sm_ticks$n.censor[k]),
        surv            = as.numeric(sm_ticks$surv[k]),
        CI95_lower      = as.numeric(sm_ticks$lower[k]),
        CI95_upper      = as.numeric(sm_ticks$upper[k]),
        stringsAsFactors = FALSE
      )
    }
  }
}

table5_sum_df  <- bind_rows(t5_sum_list)
table5_risk_df <- bind_rows(t5_risk_list)
write.csv(table5_sum_df,  file.path(tab_dir, "Table5_KM_summary.csv"), row.names = FALSE)
write.csv(table5_risk_df, file.path(tab_dir, "Table5_KM_risktable_data.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. Caveated 1-Stage IPD Stratified Cox -> SuppTable_IPD_stratified_Cox.csv
# ------------------------------------------------------------------------------
ipd_caveats <- paste(
  "CAVEATS:",
  "(1) Age_std uses Age>=18m in SEQC/TARGET vs Age>1y in Versteeg;",
  "(2) TARGET is heavily high-risk enriched (all 31 non-Stage4 cases have 0 events, ~81% COG high-risk) vs population-based SEQC/Versteeg;",
  "(3) Cross-platform OAZ2 scale differs (SEQC RNA-seq log2RPM vs TARGET HuEx 1.0 ST vs Versteeg U133+2.0 MAS5 log2), so within-cohort 1-SD mixes platform and biological variance;",
  "(4) Versteeg strict all-cause OS includes 3 non-tumor deaths (33 vs 30 NTI)."
)

# Harmonized IPD dataframe builder
build_ipd_df <- function(req_cols, filter_expr = NULL, exclude_target_qc_mismatch = FALSE) {
  t_use <- if (exclude_target_qc_mismatch) subset(targ, !QC_sex_mismatch) else targ
  common_cols <- c("sample_id", "cohort", "OAZ2", "MNA", "OS_days", "OS_event", "Age_std", "Stage4")
  comb <- bind_rows(
    seqc[, common_cols],
    t_use[, common_cols],
    ver[, common_cols]
  )
  if (!is.null(filter_expr)) {
    comb <- comb[eval(filter_expr, envir = comb), , drop = FALSE]
  }
  comb <- comb[complete.cases(comb[, req_cols, drop = FALSE]), , drop = FALSE]

  # 1-SD Consistency Rule: standardize OAZ2 within each cohort of THIS exact complete-case subset
  comb <- comb %>%
    group_by(cohort) %>%
    mutate(
      OAZ2_mean_cohort = mean(OAZ2),
      OAZ2_sd_cohort   = sd(OAZ2),
      OAZ2_z           = as.numeric(scale(OAZ2, center = TRUE, scale = TRUE))
    ) %>%
    ungroup() %>%
    as.data.frame()
  comb$cohort <- factor(comb$cohort, levels = c("SEQC", "TARGET", "Versteeg"))
  comb
}

fit_ipd_model <- function(model_id, model_label, subgroup, adjustment, rhs_str,
                          req_cols, filter_expr = NULL, exclude_target_qc_mismatch = FALSE,
                          lrt_drop_term = NULL, test_cohort_het = TRUE) {
  ipd <- build_ipd_df(req_cols, filter_expr, exclude_target_qc_mismatch)
  n_complete <- nrow(ipd)
  events     <- sum(ipd$OS_event == 1)

  # Per-cohort breakdown string for full auditability of 1-SD rule
  bk <- ipd %>%
    group_by(cohort) %>%
    summarise(
      n = n(),
      e = sum(OS_event == 1),
      m = mean(OAZ2),
      s = sd(OAZ2),
      .groups = "drop"
    )
  cohort_bk_str <- paste(
    sprintf("%s(n=%d,e=%d,mean=%.4f,sd=%.4f)", bk$cohort, bk$n, bk$e, bk$m, bk$s),
    collapse = "; "
  )

  fml_str <- paste0("Surv(OS_days, OS_event) ~ ", rhs_str)
  fml     <- as.formula(fml_str)
  warns <- character(0)
  fit <- withCallingHandlers(
    coxph(fml, data = ipd),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  sm <- summary(fit)
  coef_mat <- sm$coefficients
  conf_mat <- sm$conf.int
  terms_nm <- rownames(coef_mat)

  # Optional term LRT (e.g. OAZ2_z:MNA)
  lrt_term_p <- NA_real_
  if (!is.null(lrt_drop_term) && lrt_drop_term == "OAZ2_z:MNA") {
    red_rhs <- gsub("OAZ2_z\\s*\\*\\s*MNA", "OAZ2_z + MNA", rhs_str)
    red_rhs <- gsub("\\+\\s*OAZ2_z:MNA", "", red_rhs)
    fit_red <- suppressWarnings(coxph(as.formula(paste0("Surv(OS_days, OS_event) ~ ", red_rhs)), data = ipd))
    aov <- anova(fit_red, fit, test = "Chisq")
    lrt_term_p <- as.numeric(aov[2, "Pr(>|Chi|)"])
  }

  # Cohort heterogeneity LRT: compare model vs model + OAZ2_z:cohort
  het_chisq <- NA_real_
  het_df    <- NA_real_
  het_p     <- NA_real_
  if (test_cohort_het) {
    het_rhs <- paste0(rhs_str, " + OAZ2_z:cohort")
    fit_het <- suppressWarnings(coxph(as.formula(paste0("Surv(OS_days, OS_event) ~ ", het_rhs)), data = ipd))
    aov_het <- anova(fit, fit_het, test = "Chisq")
    het_chisq <- as.numeric(aov_het$Chisq[2])
    het_df    <- as.numeric(aov_het$Df[2])
    het_p     <- as.numeric(aov_het[2, "Pr(>|Chi|)"])
  }

  zph_tbl <- tryCatch(suppressWarnings(as.data.frame(cox.zph(fit)$table)), error = function(e) NULL)
  zph_glob_p <- if (!is.null(zph_tbl) && "GLOBAL" %in% rownames(zph_tbl)) zph_tbl["GLOBAL", "p"] else NA_real_
  zph_oaz2_p <- if (!is.null(zph_tbl) && "OAZ2_z" %in% rownames(zph_tbl)) zph_tbl["OAZ2_z", "p"] else NA_real_

  warn_str <- paste(unique(trimws(warns)), collapse = " | ")
  if (!nzchar(warn_str)) warn_str <- "none"

  ipd_lrt_col <- if (is.null(lrt_drop_term)) rep(NA_real_, length(terms_nm)) else ifelse(terms_nm == lrt_drop_term, lrt_term_p, NA_real_)

  data.frame(
    model_id              = model_id,
    model_label           = model_label,
    subgroup              = subgroup,
    adjustment            = adjustment,
    formula               = fml_str,
    n_complete            = n_complete,
    events                = events,
    cohort_sd_breakdown   = cohort_bk_str,
    term                  = terms_nm,
    coef                  = as.numeric(coef_mat[, "coef"]),
    se_coef               = as.numeric(coef_mat[, "se(coef)"]),
    HR                    = as.numeric(conf_mat[, "exp(coef)"]),
    CI95_lower            = as.numeric(conf_mat[, "lower .95"]),
    CI95_upper            = as.numeric(conf_mat[, "upper .95"]),
    z_stat                = as.numeric(coef_mat[, "z"]),
    p_wald                = as.numeric(coef_mat[, "Pr(>|z|)"]),
    p_LRT_interaction     = ipd_lrt_col,
    OAZ2_cohort_het_chisq = ifelse(terms_nm == "OAZ2_z", het_chisq, NA_real_),
    OAZ2_cohort_het_df    = ifelse(terms_nm == "OAZ2_z", het_df, NA_real_),
    OAZ2_cohort_het_p     = ifelse(terms_nm == "OAZ2_z", het_p, NA_real_),
    coxzph_OAZ2_p         = zph_oaz2_p,
    coxzph_global_p       = zph_glob_p,
    convergence_warning   = warn_str,
    caveats               = ipd_caveats,
    stringsAsFactors      = FALSE
  )
}

ipd_list <- list(
  # 1. Overall Interaction (Age_std + Stage4 + strata(cohort))
  fit_ipd_model(
    model_id = "IPD_Overall_Interaction_Adj",
    model_label = "1-Stage IPD Overall Interaction (Age_std + Stage4 + strata(cohort))",
    subgroup = "Overall", adjustment = "Age_std+Stage4+strata(cohort)",
    rhs_str = "OAZ2_z * MNA + Age_std + Stage4 + strata(cohort)",
    req_cols = c("OS_days", "OS_event", "OAZ2", "MNA", "Age_std", "Stage4"),
    lrt_drop_term = "OAZ2_z:MNA"
  ),
  # 2. Overall Interaction PH-absorbed (strata(cohort, Age_std, MNA))
  fit_ipd_model(
    model_id = "IPD_Overall_Interaction_PH_strata",
    model_label = "1-Stage IPD Overall Interaction PH-absorbed (Stage4 + strata(cohort, Age_std, MNA))",
    subgroup = "Overall", adjustment = "Stage4+strata(cohort,Age_std,MNA)",
    rhs_str = "OAZ2_z + OAZ2_z:MNA + Stage4 + strata(cohort, Age_std, MNA)",
    req_cols = c("OS_days", "OS_event", "OAZ2", "MNA", "Age_std", "Stage4"),
    lrt_drop_term = "OAZ2_z:MNA"
  ),
  # 3. IPD non-MNA (Age_std + Stage4 + strata(cohort))
  fit_ipd_model(
    model_id = "IPD_nonMNA_Adj",
    model_label = "1-Stage IPD non-MNA (Age_std + Stage4 + strata(cohort))",
    subgroup = "non-MNA", adjustment = "Age_std+Stage4+strata(cohort)",
    rhs_str = "OAZ2_z + Age_std + Stage4 + strata(cohort)",
    req_cols = c("OS_days", "OS_event", "OAZ2", "Age_std", "Stage4"),
    filter_expr = quote(MNA == 0)
  ),
  # 4. IPD non-MNA PH-absorbed (strata(cohort, Age_std, Stage4))
  fit_ipd_model(
    model_id = "IPD_nonMNA_PH_strata",
    model_label = "1-Stage IPD non-MNA PH-absorbed (strata(cohort, Age_std, Stage4))",
    subgroup = "non-MNA", adjustment = "strata(cohort,Age_std,Stage4)",
    rhs_str = "OAZ2_z + strata(cohort, Age_std, Stage4)",
    req_cols = c("OS_days", "OS_event", "OAZ2", "Age_std", "Stage4"),
    filter_expr = quote(MNA == 0)
  ),
  # 5. IPD non-MNA Unadjusted (strata(cohort))
  fit_ipd_model(
    model_id = "IPD_nonMNA_Unadj",
    model_label = "1-Stage IPD non-MNA (Unadjusted + strata(cohort))",
    subgroup = "non-MNA", adjustment = "strata(cohort)",
    rhs_str = "OAZ2_z + strata(cohort)",
    req_cols = c("OS_days", "OS_event", "OAZ2"),
    filter_expr = quote(MNA == 0)
  ),
  # 6. IPD non-MNA QC-clean (excluding 2 TARGET sex-mismatch samples)
  fit_ipd_model(
    model_id = "IPD_nonMNA_QCclean_Adj",
    model_label = "1-Stage IPD non-MNA QC-clean (Age_std + Stage4 + strata(cohort))",
    subgroup = "non-MNA_QCclean", adjustment = "Age_std+Stage4+strata(cohort)",
    rhs_str = "OAZ2_z + Age_std + Stage4 + strata(cohort)",
    req_cols = c("OS_days", "OS_event", "OAZ2", "Age_std", "Stage4"),
    filter_expr = quote(MNA == 0),
    exclude_target_qc_mismatch = TRUE
  ),
  # 7. IPD MNA (contrast stratum: strata(cohort) & Age_std + Stage4 + strata(cohort))
  fit_ipd_model(
    model_id = "IPD_MNA_Adj",
    model_label = "1-Stage IPD MNA (Age_std + Stage4 + strata(cohort))",
    subgroup = "MNA", adjustment = "Age_std+Stage4+strata(cohort)",
    rhs_str = "OAZ2_z + Age_std + Stage4 + strata(cohort)",
    req_cols = c("OS_days", "OS_event", "OAZ2", "Age_std", "Stage4"),
    filter_expr = quote(MNA == 1)
  ),
  fit_ipd_model(
    model_id = "IPD_MNA_Unadj",
    model_label = "1-Stage IPD MNA (Unadjusted + strata(cohort))",
    subgroup = "MNA", adjustment = "strata(cohort)",
    rhs_str = "OAZ2_z + strata(cohort)",
    req_cols = c("OS_days", "OS_event", "OAZ2"),
    filter_expr = quote(MNA == 1)
  )
)

ipd_df <- bind_rows(ipd_list)
write.csv(ipd_df, file.path(tab_dir, "SuppTable_IPD_stratified_Cox.csv"), row.names = FALSE)

cat("Survival analysis script completed successfully.\n")
cat("Rows written:\n")
cat("  Table4_Cox_interaction_and_stratified.csv :", nrow(table4_df), "\n")
cat("  SuppTable_Cox_PH_and_sensitivity.csv      :", nrow(supp_df), "\n")
cat("  Table5_KM_summary.csv                     :", nrow(table5_sum_df), "\n")
cat("  Table5_KM_risktable_data.csv              :", nrow(table5_risk_df), "\n")
cat("  SuppTable_IPD_stratified_Cox.csv          :", nrow(ipd_df), "\n")
