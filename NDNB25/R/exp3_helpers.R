#' Experiment 3 (Fig4F: cAMP Glucose Dose-Response, EPAC Sensor) Helpers
#'
#' Modular helper functions for analyzing HSP90beta Experiment 3 (`Fig4F`:
#' `2.8`, `8`, and `16.7` mM glucose repeated measures on islets nested within
#' 3 mice) using `nlme` mixed-effects models on `log(value)`, displayed in
#' original units with Okabe-Ito mouse coloring.

#' Colorblind-safe Okabe-Ito palette for Experiment 3 mice (`M1`-`M3`)
#'
#' @return Named character vector of hex colors.
exp3_mouse_palette <- function() {
  c(
    M1 = "#E69F00",
    M2 = "#56B4E9",
    M3 = "#009E73"
  )
}

#' Vectorized p-value formatter for plot annotations
#'
#' @param p Numeric vector of p-values.
#' @return Character vector of formatted labels.
format_p_label_exp3 <- function(p) {
  dplyr::case_when(
    base::is.na(p) ~ "p = NA",
    p < 0.0001 ~ "p < 0.0001",
    TRUE ~ base::sprintf("p = %.4f", p)
  )
}

#' Load and validate Experiment 3 tidy dataset
#'
#' @param path Character path to `exp3.rds`.
#' @return A tibble with `log_value` added.
load_exp3_data <- function(path) {
  df <- base::readRDS(path)
  df |>
    dplyr::mutate(
      treatment = stats::relevel(base::as.factor(treatment), ref = "DMSO"),
      mouse = base::factor(mouse, levels = c("M1", "M2", "M3")),
      condition = base::factor(base::as.character(condition), levels = c("2.8", "8", "16.7")),
      log_value = base::log(value)
    )
}

#' Step 1: Fit overall repeated-measures GRCBD LMM for Fig4F
#'
#' Fits `log(value) ~ treatment * condition` with `random = ~ 1 | mouse_uid / islet_id`,
#' comparing homoscedastic (`m0`), dose-heteroscedastic (`m_het`), and
#' dose-heteroscedastic + AR(1) serial correlation (`m_ar1`) via REML LRT,
#' plus nested Excel `block` sensitivity (`m_block`).
#'
#' @param df Tibble from `load_exp3_data()`.
#' @return List of fitted models, LRT table, Type III ANOVA, and summary row.
fit_exp3_overall <- function(df) {
  dat <- df |>
    dplyr::mutate(
      cond_num = base::as.integer(condition),
      mouse_uid = base::as.factor(mouse_uid),
      islet_id = base::as.factor(islet_id),
      block_id = base::interaction(mouse_uid, block, drop = TRUE)
    )

  ctrl <- nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)

  m0 <- nlme::lme(
    fixed = log_value ~ treatment * condition,
    random = ~ 1 | mouse_uid / islet_id,
    data = dat,
    method = "REML",
    control = ctrl
  )

  m_het <- nlme::lme(
    fixed = log_value ~ treatment * condition,
    random = ~ 1 | mouse_uid / islet_id,
    weights = nlme::varIdent(form = ~ 1 | condition),
    data = dat,
    method = "REML",
    control = ctrl
  )

  m_ar1 <- nlme::lme(
    fixed = log_value ~ treatment * condition,
    random = ~ 1 | mouse_uid / islet_id,
    weights = nlme::varIdent(form = ~ 1 | condition),
    correlation = nlme::corAR1(form = ~ cond_num | mouse_uid / islet_id),
    data = dat,
    method = "REML",
    control = ctrl
  )

  lrt_tbl <- stats::anova(m0, m_het, m_ar1)
  use_het <- !base::is.na(lrt_tbl$`p-value`[2]) && lrt_tbl$`p-value`[2] < 0.05
  use_ar1 <- !base::is.na(lrt_tbl$`p-value`[3]) && lrt_tbl$`p-value`[3] < 0.05

  primary_fit <- if (use_ar1) m_ar1 else if (use_het) m_het else m0
  primary_name <- if (use_ar1) {
    "RM-GRCBD (varIdent + AR1)"
  } else if (use_het) {
    "RM-GRCBD (varIdent)"
  } else {
    "RM-GRCBD (homoscedastic)"
  }

  m_block <- base::tryCatch(
    nlme::lme(
      fixed = log_value ~ treatment * condition,
      random = ~ 1 | mouse_uid / block_id / islet_id,
      weights = if (use_het || use_ar1) nlme::varIdent(form = ~ 1 | condition) else NULL,
      correlation = if (use_ar1) nlme::corAR1(form = ~ cond_num | mouse_uid / block_id / islet_id) else NULL,
      data = dat,
      method = "REML",
      control = ctrl
    ),
    error = function(e) NULL
  )

  anova_iii <- stats::anova(primary_fit, type = "marginal")
  phi_est <- if (use_ar1) {
    base::as.numeric(stats::coef(primary_fit$modelStruct$corStruct, unconstrained = FALSE))
  } else {
    NA_real_
  }

  summary_row <- tibble::tibble(
    figure_panel = "Fig4F",
    model = primary_name,
    n_obs = base::nrow(dat),
    n_islets = dplyr::n_distinct(dat$islet_id),
    lrt_het_p = lrt_tbl$`p-value`[2],
    lrt_ar1_p = lrt_tbl$`p-value`[3],
    ar1_phi = phi_est,
    F_treatment = anova_iii["treatment", "F-value"],
    p_treatment = anova_iii["treatment", "p-value"],
    F_condition = anova_iii["condition", "F-value"],
    p_condition = anova_iii["condition", "p-value"],
    F_interaction = anova_iii["treatment:condition", "F-value"],
    p_interaction = anova_iii["treatment:condition", "p-value"],
    block_trt_p = if (!base::is.null(m_block)) {
      stats::anova(m_block, type = "marginal")["treatment", "p-value"]
    } else {
      NA_real_
    },
    block_int_p = if (!base::is.null(m_block)) {
      stats::anova(m_block, type = "marginal")["treatment:condition", "p-value"]
    } else {
      NA_real_
    }
  )

  base::list(
    primary_fit = primary_fit,
    primary_name = primary_name,
    m0 = m0,
    m_het = m_het,
    m_ar1 = m_ar1,
    m_block = m_block,
    lrt_tbl = lrt_tbl,
    anova_iii = anova_iii,
    summary_row = summary_row
  )
}

#' Step 2: Fit per-glucose-dose GRCBD models and compute BLUP-adjusted values
#'
#' Mirrors Experiment 1 (`chats/analysis1.md`) for each glucose concentration
#' (`2.8`, `8`, `16.7` mM): fits `log(value) ~ treatment` with
#' `random = ~ 1 | mouse_uid` (+ `varIdent(~ 1 | treatment)` when LRT `p < 0.05`),
#' BH-adjusted p-values across the 3 doses, `mouse:treatment` sensitivity check,
#' and per-dose BLUP, unweighted, and Mark's pooled mouse-adjusted values.
#'
#' @param df Tibble from `load_exp3_data()`.
#' @return List with `cond_summary`, `est_tbl`, and `adj_df`.
fit_exp3_by_dose <- function(df) {
  cond_levels <- c("2.8", "8", "16.7")
  ctrl <- nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)

  per_cond <- purrr::map(cond_levels, function(cl) {
    sub <- df |>
      dplyr::filter(base::as.character(condition) == cl) |>
      dplyr::mutate(mouse_uid = base::as.factor(mouse_uid))

    m_ri <- nlme::lme(
      fixed = log_value ~ treatment,
      random = ~ 1 | mouse_uid,
      data = sub,
      method = "REML",
      control = ctrl
    )
    m_ri_het <- nlme::lme(
      fixed = log_value ~ treatment,
      random = ~ 1 | mouse_uid,
      weights = nlme::varIdent(form = ~ 1 | treatment),
      data = sub,
      method = "REML",
      control = ctrl
    )
    lrt_het <- stats::anova(m_ri, m_ri_het)
    het_p <- lrt_het$`p-value`[2]
    use_het <- !base::is.na(het_p) && het_p < 0.05
    fit <- if (use_het) m_ri_het else m_ri

    m_int <- base::tryCatch(
      nlme::lme(
        fixed = log_value ~ treatment,
        random = ~ 1 | mouse_uid / treatment,
        weights = if (use_het) nlme::varIdent(form = ~ 1 | treatment) else NULL,
        data = sub,
        method = "REML",
        control = ctrl
      ),
      error = function(e) NULL
    )
    int_p <- if (!base::is.null(m_int)) {
      base::summary(m_int)$tTable["treatmentNDNB25", "p-value"]
    } else {
      NA_real_
    }

    tt <- base::summary(fit)$tTable
    beta0 <- tt["(Intercept)", "Value"]
    se0 <- tt["(Intercept)", "Std.Error"]
    beta1 <- tt["treatmentNDNB25", "Value"]
    se1 <- tt["treatmentNDNB25", "Std.Error"]
    df1 <- tt["treatmentNDNB25", "DF"]
    tval <- tt["treatmentNDNB25", "t-value"]
    pval <- tt["treatmentNDNB25", "p-value"]

    vcov_mat <- stats::vcov(fit)
    se_nd <- base::sqrt(vcov_mat[1, 1] + vcov_mat[2, 2] + 2 * vcov_mat[1, 2])
    tcrit_trt <- stats::qt(0.975, df = df1)
    tcrit_m <- stats::qt(0.975, df = base::nlevels(sub$mouse_uid) - 1)

    vc <- nlme::VarCorr(fit)
    var_mouse <- base::as.numeric(vc[1, "Variance"])
    var_resid <- base::as.numeric(vc[2, "Variance"])
    icc_mouse <- var_mouse / (var_mouse + var_resid)

    re_m <- nlme::ranef(fit, level = 1)
    blup_df <- tibble::tibble(
      mouse_uid = base::rownames(re_m),
      u_mouse = base::as.numeric(re_m[, 1])
    )
    unw_df <- sub |>
      dplyr::group_by(mouse_uid, treatment) |>
      dplyr::summarise(cm = base::mean(log_value), .groups = "drop") |>
      dplyr::group_by(mouse_uid) |>
      dplyr::summarise(unw_m = base::mean(cm), .groups = "drop")
    grand_unw <- base::mean(unw_df$unw_m)

    mark_df <- sub |>
      dplyr::group_by(mouse_uid) |>
      dplyr::summarise(pool_m = base::mean(value), .groups = "drop")
    grand_mark <- base::mean(mark_df$pool_m)

    adj <- sub |>
      dplyr::mutate(mouse_uid = base::as.character(mouse_uid)) |>
      dplyr::left_join(blup_df, by = "mouse_uid") |>
      dplyr::left_join(
        dplyr::mutate(unw_df, mouse_uid = base::as.character(mouse_uid)),
        by = "mouse_uid"
      ) |>
      dplyr::left_join(
        dplyr::mutate(mark_df, mouse_uid = base::as.character(mouse_uid)),
        by = "mouse_uid"
      ) |>
      dplyr::mutate(
        value_raw = value,
        value_blup = base::exp(log_value - u_mouse),
        value_unweighted = base::exp(log_value - unw_m + grand_unw),
        value_mark = (value - pool_m) + grand_mark
      ) |>
      dplyr::select(-unw_m, -pool_m)

    est <- tibble::tibble(
      figure_panel = "Fig4F",
      condition = base::factor(cl, levels = cond_levels),
      glucose_mM = sub$glucose_mM[1],
      treatment = base::factor(c("DMSO", "NDNB25"), levels = c("DMSO", "NDNB25")),
      estimate = base::exp(c(beta0, beta0 + beta1)),
      ci_low = base::exp(c(beta0 - tcrit_m * se0, beta0 + beta1 - tcrit_m * se_nd)),
      ci_high = base::exp(c(beta0 + tcrit_m * se0, beta0 + beta1 + tcrit_m * se_nd))
    )

    srow <- tibble::tibble(
      figure_panel = "Fig4F",
      condition = base::factor(cl, levels = cond_levels),
      glucose_mM = sub$glucose_mM[1],
      n_DMSO = base::sum(sub$treatment == "DMSO"),
      n_NDNB25 = base::sum(sub$treatment == "NDNB25"),
      model = if (use_het) "GRCBD (het)" else "GRCBD (hom)",
      gm_DMSO = base::exp(beta0),
      gm_NDNB25 = base::exp(beta0 + beta1),
      ratio = base::exp(beta1),
      ci_low = base::exp(beta1 - tcrit_trt * se1),
      ci_high = base::exp(beta1 + tcrit_trt * se1),
      df = df1,
      t_value = tval,
      p_value = pval,
      int_p = int_p,
      icc_mouse = icc_mouse
    )

    base::list(srow = srow, est = est, adj = adj)
  })

  cond_summary <- purrr::map_dfr(per_cond, "srow") |>
    dplyr::mutate(p_adj_bh = stats::p.adjust(p_value, method = "BH"))
  est_tbl <- purrr::map_dfr(per_cond, "est")
  adj_df <- purrr::map_dfr(per_cond, "adj") |>
    dplyr::mutate(condition = base::factor(base::as.character(condition), levels = cond_levels))

  base::list(
    cond_summary = cond_summary,
    est_tbl = est_tbl,
    adj_df = adj_df
  )
}

#' Step 3: Fit Fig4F glucose dose-response slope, segment, and curvature analyses
#'
#' Mirrors Step 3 of Experiment 2 (`fit_exp2_fig4h_slopes()`):
#' - Two-stage islet-level OLS `log(value) ~ log10(glucose_mM)` (centered at 8 mM)
#'   analyzed via GRCBD LMM (`slope ~ treatment`, `random = ~ 1 | mouse_uid`,
#'   selecting `varIdent` via REML LRT), plus `mouse:treatment` check.
#' - Islet-level segment contrasts (`8 vs 2.8` mM dip and `16.7 vs 8` mM rebound)
#'   via GRCBD LMM.
#' - One-stage joint random-slope LMM and quadratic curvature LMM (`I(log10_gluc_c^2)`).
#'
#' @param df Tibble from `load_exp3_data()`.
#' @return List with `slopes_adj`, `primary_fit`, `m_dip`, `m_rebound`,
#'   `m_joint`, `m_quad`, `est_tbl`, and `summary_row`.
fit_exp3_glucose_slopes <- function(df) {
  dat <- df |>
    dplyr::mutate(
      log10_gluc = base::log10(glucose_mM),
      log10_gluc_c = log10_gluc - base::log10(8),
      mouse_uid = base::as.factor(mouse_uid),
      islet_id = base::as.factor(islet_id)
    )

  islet_slopes <- dat |>
    dplyr::group_by(figure_panel, assay, sensor, mouse, mouse_uid, date, treatment, block, islet_id) |>
    dplyr::summarise(
      n_doses = dplyr::n(),
      slope = stats::coef(stats::lm(log_value ~ log10_gluc_c))[2],
      intercept_8mM = stats::coef(stats::lm(log_value ~ log10_gluc_c))[1],
      dip_8_vs_2.8 = log_value[condition == "8"] - log_value[condition == "2.8"],
      rebound_16.7_vs_8 = log_value[condition == "16.7"] - log_value[condition == "8"],
      .groups = "drop"
    )

  ctrl <- nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
  m_ri <- nlme::lme(
    fixed = slope ~ treatment,
    random = ~ 1 | mouse_uid,
    data = islet_slopes,
    method = "REML",
    control = ctrl
  )
  m_ri_het <- nlme::lme(
    fixed = slope ~ treatment,
    random = ~ 1 | mouse_uid,
    weights = nlme::varIdent(form = ~ 1 | treatment),
    data = islet_slopes,
    method = "REML",
    control = ctrl
  )
  lrt_het <- stats::anova(m_ri, m_ri_het)
  use_het <- !base::is.na(lrt_het$`p-value`[2]) && lrt_het$`p-value`[2] < 0.05
  primary_fit <- if (use_het) m_ri_het else m_ri
  primary_name <- if (use_het) "GRCBD LMM (heteroscedastic)" else "GRCBD LMM (homoscedastic)"

  m_int <- nlme::lme(
    fixed = slope ~ treatment,
    random = ~ 1 | mouse_uid / treatment,
    weights = if (use_het) nlme::varIdent(form = ~ 1 | treatment) else NULL,
    data = islet_slopes,
    method = "REML",
    control = ctrl
  )

  m_dip <- nlme::lme(
    fixed = dip_8_vs_2.8 ~ treatment,
    random = ~ 1 | mouse_uid,
    data = islet_slopes,
    method = "REML",
    control = ctrl
  )
  m_rebound <- nlme::lme(
    fixed = rebound_16.7_vs_8 ~ treatment,
    random = ~ 1 | mouse_uid,
    data = islet_slopes,
    method = "REML",
    control = ctrl
  )

  m_joint <- nlme::lme(
    fixed = log_value ~ treatment * log10_gluc_c,
    random = base::list(mouse_uid = ~ 1, islet_id = ~ log10_gluc_c),
    data = dat,
    method = "REML",
    control = ctrl
  )
  m_quad <- nlme::lme(
    fixed = log_value ~ treatment * (log10_gluc_c + base::I(log10_gluc_c^2)),
    random = base::list(mouse_uid = ~ 1, islet_id = ~ log10_gluc_c),
    data = dat,
    method = "REML",
    control = ctrl
  )

  tt <- base::summary(primary_fit)$tTable
  beta0 <- tt["(Intercept)", "Value"]
  se0 <- tt["(Intercept)", "Std.Error"]
  beta1 <- tt["treatmentNDNB25", "Value"]
  se1 <- tt["treatmentNDNB25", "Std.Error"]
  df1 <- tt["treatmentNDNB25", "DF"]
  tval <- tt["treatmentNDNB25", "t-value"]
  pval <- tt["treatmentNDNB25", "p-value"]

  vcov_mat <- stats::vcov(primary_fit)
  se_nd <- base::sqrt(vcov_mat[1, 1] + vcov_mat[2, 2] + 2 * vcov_mat[1, 2])
  tcrit_trt <- stats::qt(0.975, df = df1)
  tcrit_m <- stats::qt(0.975, df = base::nlevels(islet_slopes$mouse_uid) - 1)

  est_tbl <- tibble::tibble(
    treatment = base::factor(c("DMSO", "NDNB25"), levels = c("DMSO", "NDNB25")),
    estimate = c(beta0, beta0 + beta1),
    ci_low = c(beta0 - tcrit_m * se0, beta0 + beta1 - tcrit_m * se_nd),
    ci_high = c(beta0 + tcrit_m * se0, beta0 + beta1 + tcrit_m * se_nd)
  )

  vc <- nlme::VarCorr(primary_fit)
  var_mouse <- base::as.numeric(vc[1, "Variance"])
  var_resid <- base::as.numeric(vc[2, "Variance"])
  icc_mouse <- var_mouse / (var_mouse + var_resid)

  re_m <- nlme::ranef(primary_fit, level = 1)
  blup_df <- tibble::tibble(
    mouse_uid = base::rownames(re_m),
    u_mouse = base::as.numeric(re_m[, 1])
  )
  unw_df <- islet_slopes |>
    dplyr::group_by(mouse_uid, treatment) |>
    dplyr::summarise(cm = base::mean(slope), .groups = "drop") |>
    dplyr::group_by(mouse_uid) |>
    dplyr::summarise(unw_m = base::mean(cm), .groups = "drop")
  grand_unw <- base::mean(unw_df$unw_m)

  mark_df <- islet_slopes |>
    dplyr::group_by(mouse_uid) |>
    dplyr::summarise(pool_m = base::mean(slope), .groups = "drop")
  grand_mark <- base::mean(mark_df$pool_m)

  slopes_adj <- islet_slopes |>
    dplyr::mutate(mouse_uid = base::as.character(mouse_uid)) |>
    dplyr::left_join(blup_df, by = "mouse_uid") |>
    dplyr::left_join(
      dplyr::mutate(unw_df, mouse_uid = base::as.character(mouse_uid)),
      by = "mouse_uid"
    ) |>
    dplyr::left_join(
      dplyr::mutate(mark_df, mouse_uid = base::as.character(mouse_uid)),
      by = "mouse_uid"
    ) |>
    dplyr::mutate(
      slope_raw = slope,
      slope_blup = slope - u_mouse,
      slope_unweighted = slope - unw_m + grand_unw,
      slope_mark = (slope - pool_m) + grand_mark
    ) |>
    dplyr::select(-unw_m, -pool_m)

  tt_dip <- base::summary(m_dip)$tTable
  tt_reb <- base::summary(m_rebound)$tTable
  tt_quad <- base::summary(m_quad)$tTable

  summary_row <- tibble::tibble(
    model = primary_name,
    slope_DMSO = beta0,
    slope_NDNB25 = beta0 + beta1,
    diff_slope = beta1,
    ci_low = beta1 - tcrit_trt * se1,
    ci_high = beta1 + tcrit_trt * se1,
    df = df1,
    t_value = tval,
    p_value = pval,
    int_p = base::summary(m_int)$tTable["treatmentNDNB25", "p-value"],
    joint_diff = base::summary(m_joint)$tTable["treatmentNDNB25:log10_gluc_c", "Value"],
    joint_p = base::summary(m_joint)$tTable["treatmentNDNB25:log10_gluc_c", "p-value"],
    quad_dmso = tt_quad["base::I(log10_gluc_c^2)", "Value"],
    quad_dmso_p = tt_quad["base::I(log10_gluc_c^2)", "p-value"],
    quad_diff = tt_quad["treatmentNDNB25:base::I(log10_gluc_c^2)", "Value"],
    quad_diff_p = tt_quad["treatmentNDNB25:base::I(log10_gluc_c^2)", "p-value"],
    dip_dmso = tt_dip["(Intercept)", "Value"],
    dip_diff = tt_dip["treatmentNDNB25", "Value"],
    dip_diff_p = tt_dip["treatmentNDNB25", "p-value"],
    rebound_dmso = tt_reb["(Intercept)", "Value"],
    rebound_diff = tt_reb["treatmentNDNB25", "Value"],
    rebound_diff_p = tt_reb["treatmentNDNB25", "p-value"],
    icc_mouse = icc_mouse
  )

  base::list(
    slopes_adj = slopes_adj,
    primary_fit = primary_fit,
    m_int = m_int,
    m_dip = m_dip,
    m_rebound = m_rebound,
    m_joint = m_joint,
    m_quad = m_quad,
    est_tbl = est_tbl,
    summary_row = summary_row
  )
}

#' Plot Fig4F standalone LMM BLUP-adjusted log-log glucose dose-response profile
#'
#' Mirrors `plot_exp2_fig4h_blup_loglog()`: both x-axis (`glucose_mM`) and
#' y-axis (`value_blup`) use `log10` scaling with original-unit tick labels.
#'
#' @param dose_res Output list from `fit_exp3_by_dose()`.
#' @param slope_res Output list from `fit_exp3_glucose_slopes()`.
#' @return A `ggplot` object.
plot_exp3_blup_loglog <- function(dose_res, slope_res) {
  pal <- exp3_mouse_palette()
  sr <- slope_res$summary_row

  mouse_means <- dose_res$adj_df |>
    dplyr::group_by(mouse, treatment, glucose_mM) |>
    dplyr::summarise(
      gm = base::exp(base::mean(base::log(value_blup))),
      .groups = "drop"
    )

  ggplot2::ggplot(
    dose_res$adj_df,
    ggplot2::aes(x = glucose_mM, y = value_blup)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(color = mouse),
      position = ggplot2::position_jitter(width = 0.03, height = 0),
      alpha = 0.28,
      size = 1.3
    ) +
    ggplot2::geom_line(
      data = mouse_means,
      ggplot2::aes(y = gm, group = mouse, color = mouse),
      linewidth = 0.85,
      alpha = 0.90
    ) +
    ggplot2::geom_point(
      data = mouse_means,
      ggplot2::aes(y = gm, fill = mouse),
      shape = 21,
      color = "black",
      size = 2.7,
      stroke = 0.65
    ) +
    ggplot2::geom_line(
      data = dose_res$est_tbl,
      ggplot2::aes(y = estimate, group = treatment),
      linewidth = 1.0,
      color = "black"
    ) +
    ggplot2::geom_errorbar(
      data = dose_res$est_tbl,
      ggplot2::aes(y = estimate, ymin = ci_low, ymax = ci_high),
      width = 0.04,
      linewidth = 0.7,
      color = "black"
    ) +
    ggplot2::facet_wrap(~ treatment, nrow = 1) +
    ggplot2::scale_x_log10(
      breaks = c(2.8, 8, 16.7),
      labels = c("2.8", "8", "16.7")
    ) +
    ggplot2::scale_y_log10(labels = scales::label_number(accuracy = 0.05)) +
    ggplot2::scale_color_manual(values = pal, name = "Mouse") +
    ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
    ggplot2::labs(
      title = "Fig4F: cAMP Glucose Dose-Response (LMM BLUP-Adjusted, Log-Log in Original Units)",
      subtitle = base::sprintf(
        "Linear slope diff = %+.4f (%s); quadratic curvature diff = %+.3f (%s)",
        sr$diff_slope, format_p_label_exp3(sr$p_value),
        sr$quad_diff, format_p_label_exp3(sr$quad_diff_p)
      ),
      x = "Glucose Concentration (mM, log10 scale)",
      y = "cAMP EPAC Ratio (original units, log10 scale)"
    ) +
    ggplot2::theme_bw(base_size = 10.5) +
    ggplot2::theme(
      legend.position = "bottom",
      strip.background = ggplot2::element_rect(fill = "grey95"),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 8.8, color = "grey25")
    )
}

#' Plot Fig4F islet glucose dose-response slopes (4-way SuperPlot or standalone BLUP PDF)
#'
#' @param slope_res Output list from `fit_exp3_glucose_slopes()`.
#' @param standalone_blup Logical; if TRUE, returns only the standalone LMM BLUP panel.
#' @return A `ggplot` object.
plot_exp3_slopes <- function(slope_res, standalone_blup = FALSE) {
  pal <- exp3_mouse_palette()
  sr <- slope_res$summary_row

  if (standalone_blup) {
    mouse_means <- slope_res$slopes_adj |>
      dplyr::group_by(mouse, treatment) |>
      dplyr::summarise(m_val = base::mean(slope_blup), .groups = "drop")

    ggplot2::ggplot(
      slope_res$slopes_adj,
      ggplot2::aes(x = treatment, y = slope_blup)
    ) +
      ggbeeswarm::geom_quasirandom(
        ggplot2::aes(color = mouse),
        width = 0.25,
        alpha = 0.42,
        size = 1.6
      ) +
      ggplot2::geom_line(
        data = mouse_means,
        ggplot2::aes(y = m_val, group = mouse, color = mouse),
        linewidth = 0.9
      ) +
      ggplot2::geom_point(
        data = mouse_means,
        ggplot2::aes(y = m_val, fill = mouse),
        shape = 21,
        color = "black",
        size = 3.2
      ) +
      ggplot2::geom_errorbar(
        data = slope_res$est_tbl,
        ggplot2::aes(y = estimate, ymin = ci_low, ymax = ci_high),
        width = 0.14,
        linewidth = 0.8,
        color = "black"
      ) +
      ggplot2::geom_crossbar(
        data = slope_res$est_tbl,
        ggplot2::aes(y = estimate, ymin = estimate, ymax = estimate),
        width = 0.30,
        linewidth = 0.7,
        color = "black"
      ) +
      ggplot2::scale_color_manual(values = pal, name = "Mouse") +
      ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
      ggplot2::labs(
        title = "Fig4F: Islet Glucose Dose-Response Slope (LMM BLUP-Adjusted)",
        subtitle = base::sprintf(
          "%s\ndiff = %+.4f (95%% CI %+.4f to %+.4f), df = %g, %s",
          sr$model, sr$diff_slope, sr$ci_low, sr$ci_high,
          sr$df, format_p_label_exp3(sr$p_value)
        ),
        x = NULL,
        y = "Slope: d log(cAMP) / d log10(Glucose mM)"
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(
        legend.position = "bottom",
        plot.subtitle = ggplot2::element_text(size = 8.8, color = "grey25")
      )
  } else {
    method_levels <- c(
      "Raw (unadjusted)",
      "LMM BLUP-adjusted",
      "Unweighted mouse-centered",
      "Mark's pooled mouse-centered"
    )
    long_df <- slope_res$slopes_adj |>
      tidyr::pivot_longer(
        cols = c(slope_raw, slope_blup, slope_unweighted, slope_mark),
        names_to = "m_key",
        values_to = "plot_val"
      ) |>
      dplyr::mutate(
        method = dplyr::recode(
          m_key,
          slope_raw = "Raw (unadjusted)",
          slope_blup = "LMM BLUP-adjusted",
          slope_unweighted = "Unweighted mouse-centered",
          slope_mark = "Mark's pooled mouse-centered"
        ),
        method = base::factor(method, levels = method_levels)
      )
    mouse_means <- long_df |>
      dplyr::group_by(method, mouse, treatment) |>
      dplyr::summarise(m_val = base::mean(plot_val), .groups = "drop")
    est_overlay <- tidyr::crossing(
      method = base::factor(method_levels, levels = method_levels),
      slope_res$est_tbl
    )

    ggplot2::ggplot(
      long_df,
      ggplot2::aes(x = treatment, y = plot_val)
    ) +
      ggbeeswarm::geom_quasirandom(
        ggplot2::aes(color = mouse),
        width = 0.25,
        alpha = 0.40,
        size = 1.4
      ) +
      ggplot2::geom_line(
        data = mouse_means,
        ggplot2::aes(y = m_val, group = mouse, color = mouse),
        linewidth = 0.85
      ) +
      ggplot2::geom_point(
        data = mouse_means,
        ggplot2::aes(y = m_val, fill = mouse),
        shape = 21,
        color = "black",
        size = 3.0
      ) +
      ggplot2::geom_errorbar(
        data = est_overlay,
        ggplot2::aes(y = estimate, ymin = ci_low, ymax = ci_high),
        width = 0.14,
        linewidth = 0.75,
        color = "black"
      ) +
      ggplot2::geom_crossbar(
        data = est_overlay,
        ggplot2::aes(y = estimate, ymin = estimate, ymax = estimate),
        width = 0.30,
        linewidth = 0.65,
        color = "black"
      ) +
      ggplot2::facet_wrap(~ method, nrow = 1) +
      ggplot2::scale_color_manual(values = pal, name = "Mouse") +
      ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
      ggplot2::labs(
        title = "Fig4F: Islet Glucose Dose-Response Slope (Raw vs. Mouse-Variation-Removed)",
        subtitle = base::sprintf(
          "%s: diff = %+.4f (95%% CI %+.4f to %+.4f), df = %g, %s | ICC(mouse) = %.1f%%",
          sr$model, sr$diff_slope, sr$ci_low, sr$ci_high,
          sr$df, format_p_label_exp3(sr$p_value), 100 * sr$icc_mouse
        ),
        x = NULL,
        y = "Slope: d log(cAMP) / d log10(Glucose mM)"
      ) +
      ggplot2::theme_bw(base_size = 10.5) +
      ggplot2::theme(
        legend.position = "bottom",
        strip.background = ggplot2::element_rect(fill = "grey95"),
        strip.text = ggplot2::element_text(face = "bold", size = 9),
        plot.subtitle = ggplot2::element_text(size = 9, color = "grey25")
      )
  }
}

#' Export tidy CSV of Fig4F islet glucose dose-response slopes and segment changes
#'
#' @param slopes_adj Tibble from `fit_exp3_glucose_slopes()$slopes_adj`.
#' @param path Character output path.
#' @return Invisibly returns the exported tibble.
write_exp3_slopes_csv <- function(slopes_adj, path) {
  out_df <- slopes_adj |>
    dplyr::select(
      figure_panel, assay, sensor, mouse, mouse_uid, date, treatment,
      block, islet_id, n_doses, intercept_8mM, dip_8_vs_2.8, rebound_16.7_vs_8,
      u_mouse, slope_raw, slope_blup, slope_unweighted, slope_mark
    )
  readr::write_csv(out_df, path)
  base::invisible(out_df)
}

#' Plot standalone LMM BLUP-adjusted Fig4F SuperPlot across 3 glucose doses
#'
#' Displays `DMSO` vs `NDNB25` within each glucose dose (`2.8`, `8`, `16.7` mM)
#' on a `log10` y-axis labeled in original EPAC ratio units, with mice color-coded
#' and BH-adjusted p-values in facet strip labels.
#'
#' @param dose_res Output list from `fit_exp3_by_dose()`.
#' @return A `ggplot` object.
plot_exp3_blup_superplot <- function(dose_res) {
  pal <- exp3_mouse_palette()

  strip_labs <- dose_res$cond_summary |>
    dplyr::mutate(
      label = base::sprintf(
        "%s mM Glucose\nratio = %.3f (%s)",
        base::as.character(condition), ratio, format_p_label_exp3(p_adj_bh)
      )
    )
  lab_map <- stats::setNames(strip_labs$label, base::as.character(strip_labs$condition))

  mouse_means <- dose_res$adj_df |>
    dplyr::group_by(condition, mouse, treatment) |>
    dplyr::summarise(
      gm = base::exp(base::mean(base::log(value_blup))),
      .groups = "drop"
    )

  ggplot2::ggplot(
    dose_res$adj_df,
    ggplot2::aes(x = treatment, y = value_blup)
  ) +
    ggbeeswarm::geom_quasirandom(
      ggplot2::aes(color = mouse),
      width = 0.25,
      alpha = 0.38,
      size = 1.4
    ) +
    ggplot2::geom_line(
      data = mouse_means,
      ggplot2::aes(y = gm, group = mouse, color = mouse),
      linewidth = 0.85,
      alpha = 0.90
    ) +
    ggplot2::geom_point(
      data = mouse_means,
      ggplot2::aes(y = gm, fill = mouse),
      shape = 21,
      color = "black",
      size = 2.9,
      stroke = 0.65
    ) +
    ggplot2::geom_errorbar(
      data = dose_res$est_tbl,
      ggplot2::aes(y = estimate, ymin = ci_low, ymax = ci_high),
      width = 0.16,
      linewidth = 0.75,
      color = "black"
    ) +
    ggplot2::geom_crossbar(
      data = dose_res$est_tbl,
      ggplot2::aes(y = estimate, ymin = estimate, ymax = estimate),
      width = 0.32,
      linewidth = 0.65,
      color = "black"
    ) +
    ggplot2::facet_wrap(
      ~ condition,
      nrow = 1,
      labeller = ggplot2::labeller(condition = lab_map)
    ) +
    ggplot2::scale_y_log10(labels = scales::label_number(accuracy = 0.05)) +
    ggplot2::scale_color_manual(values = pal, name = "Mouse") +
    ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
    ggplot2::labs(
      title = "Fig4F: cAMP Glucose Dose-Response (EPAC Sensor, LMM BLUP-Adjusted)",
      subtitle = "Per-dose GRCBD LMM on log(value); BH-adjusted p shown in strip labels (semi-log, original units)",
      x = NULL,
      y = "cAMP EPAC Ratio (original units, log10 scale)"
    ) +
    ggplot2::theme_bw(base_size = 10.5) +
    ggplot2::theme(
      legend.position = "bottom",
      strip.background = ggplot2::element_rect(fill = "grey95"),
      strip.text = ggplot2::element_text(face = "bold", size = 9),
      plot.subtitle = ggplot2::element_text(size = 8.8, color = "grey25")
    )
}

#' Plot 4-way normalization comparison across the 3 glucose doses
#'
#' @param dose_res Output list from `fit_exp3_by_dose()`.
#' @return A `ggplot` object.
plot_exp3_norm_comparison <- function(dose_res) {
  pal <- exp3_mouse_palette()
  method_levels <- c(
    "Raw (unadjusted)",
    "LMM BLUP-adjusted",
    "Unweighted mouse-centered",
    "Mark's pooled (per dose)"
  )

  long_df <- dose_res$adj_df |>
    tidyr::pivot_longer(
      cols = c(value_raw, value_blup, value_unweighted, value_mark),
      names_to = "m_key",
      values_to = "plot_val"
    ) |>
    dplyr::mutate(
      method = dplyr::recode(
        m_key,
        value_raw = "Raw (unadjusted)",
        value_blup = "LMM BLUP-adjusted",
        value_unweighted = "Unweighted mouse-centered",
        value_mark = "Mark's pooled (per dose)"
      ),
      method = base::factor(method, levels = method_levels),
      dose_lab = base::factor(
        base::paste0(base::as.character(condition), " mM"),
        levels = c("2.8 mM", "8 mM", "16.7 mM")
      )
    )

  mouse_means <- long_df |>
    dplyr::group_by(method, dose_lab, mouse, treatment) |>
    dplyr::summarise(
      gm = base::exp(base::mean(base::log(base::pmax(plot_val, 1e-9)))),
      .groups = "drop"
    )

  ggplot2::ggplot(
    long_df,
    ggplot2::aes(x = treatment, y = plot_val)
  ) +
    ggbeeswarm::geom_quasirandom(
      ggplot2::aes(color = mouse),
      width = 0.25,
      alpha = 0.30,
      size = 1.0
    ) +
    ggplot2::geom_line(
      data = mouse_means,
      ggplot2::aes(y = gm, group = mouse, color = mouse),
      linewidth = 0.75
    ) +
    ggplot2::geom_point(
      data = mouse_means,
      ggplot2::aes(y = gm, fill = mouse),
      shape = 21,
      color = "black",
      size = 2.2
    ) +
    ggplot2::facet_grid(method ~ dose_lab) +
    ggplot2::scale_y_log10(labels = scales::label_number(accuracy = 0.05)) +
    ggplot2::scale_color_manual(values = pal, name = "Mouse") +
    ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
    ggplot2::labs(
      title = "Fig4F: cAMP Glucose Dose-Response (Raw vs. Mouse-Variation-Removed)",
      subtitle = "Semi-log scale in original units across 2.8, 8, and 16.7 mM glucose",
      x = NULL,
      y = "cAMP EPAC Ratio (original units, log10 scale)"
    ) +
    ggplot2::theme_bw(base_size = 9.5) +
    ggplot2::theme(
      legend.position = "bottom",
      strip.background = ggplot2::element_rect(fill = "grey95"),
      strip.text = ggplot2::element_text(face = "bold", size = 8.5)
    )
}

#' Plot normalized residual diagnostics for overall Fig4F model
#'
#' @param overall_res Output list from `fit_exp3_overall()`.
#' @return A `patchwork` ggplot object.
plot_exp3_diagnostics <- function(overall_res) {
  fit <- overall_res$primary_fit
  diag_df <- tibble::tibble(
    fitted = base::as.numeric(stats::fitted(fit)),
    resid = base::as.numeric(stats::resid(fit, type = "normalized"))
  )

  p_rf <- ggplot2::ggplot(diag_df, ggplot2::aes(x = fitted, y = resid)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
    ggplot2::geom_point(alpha = 0.35, size = 1.3, color = "#0072B2") +
    ggplot2::labs(
      title = "Normalized Residuals vs. Fitted Values",
      x = "Fitted log(value)",
      y = "Normalized residual"
    ) +
    ggplot2::theme_bw(base_size = 10.5)

  p_qq <- ggplot2::ggplot(diag_df, ggplot2::aes(sample = resid)) +
    ggplot2::stat_qq(alpha = 0.45, size = 1.3, color = "#0072B2") +
    ggplot2::stat_qq_line(color = "#D55E00", linewidth = 0.7) +
    ggplot2::labs(
      title = "Normal Q-Q Plot of Normalized Residuals",
      x = "Theoretical quantiles",
      y = "Sample quantiles"
    ) +
    ggplot2::theme_bw(base_size = 10.5)

  patchwork::wrap_plots(p_rf, p_qq, ncol = 2)
}

#' Export tidy CSV of raw and per-dose mouse-adjusted Fig4F values
#'
#' @param adj_df Tibble from `fit_exp3_by_dose()$adj_df`.
#' @param path Character output path.
#' @return Invisibly returns the exported tibble.
write_exp3_blup_csv <- function(adj_df, path) {
  out_df <- adj_df |>
    dplyr::select(
      figure_panel, assay, sensor, mouse, mouse_uid, date, treatment,
      block, excel_row, islet_id, condition, glucose_mM, u_mouse,
      value_raw, value_blup, value_unweighted, value_mark
    )
  readr::write_csv(out_df, path)
  base::invisible(out_df)
}
