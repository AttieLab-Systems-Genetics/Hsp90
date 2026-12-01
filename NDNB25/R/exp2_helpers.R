#' Experiment 2 Analysis and Visualization Helpers
#'
#' Modular helper functions for analyzing HSP90beta Experiment 2
#' (`Fig4H`: IBMX dose-response on EPAC, `Fig4J`: PDE inhibitors on EPAC,
#' `Fig4L`: PDE inhibitors on Lyn-AKAR4) using repeated-measures and GRCBD
#' mixed-effects models (`nlme`) on `log(value)`, displayed in original units
#' (log-log for `Fig4H`, semi-log for `Fig4J` and `Fig4L`).

#' Colorblind-safe Okabe-Ito palette for Experiment 2 mice (`M1`-`M3`)
#'
#' @return Named character vector of hex colors.
exp2_mouse_palette <- function() {
  c(
    M1 = "#E69F00",
    M2 = "#56B4E9",
    M3 = "#009E73"
  )
}

#' Format a p-value concisely for plot annotations
#'
#' @param p Numeric p-value.
#' @return Character string such as `"p = 0.0031"` or `"p < 0.0001"`.
format_p_label_exp2 <- function(p) {
  dplyr::case_when(
    base::is.na(p) ~ "p = NA",
    p < 0.0001 ~ "p < 0.0001",
    TRUE ~ base::sprintf("p = %.4f", p)
  )
}

#' Load and validate Experiment 2 tidy dataset
#'
#' @param path Character path to `exp2.rds`.
#' @return A tibble containing validated Experiment 2 measurements.
load_exp2_data <- function(path) {
  df <- base::readRDS(path)
  req_cols <- c(
    "figure_panel", "assay", "sensor", "mouse", "mouse_uid",
    "treatment", "block", "islet_id", "condition", "dose_uM", "value"
  )
  missing_cols <- base::setdiff(req_cols, base::names(df))
  if (base::length(missing_cols) > 0L) {
    base::stop(
      "Missing expected columns in exp2.rds: ",
      base::paste(missing_cols, collapse = ", ")
    )
  }
  df |>
    dplyr::mutate(
      treatment = stats::relevel(base::as.factor(treatment), ref = "DMSO"),
      mouse = base::factor(mouse, levels = base::paste0("M", 1:3)),
      log_value = base::log(value)
    )
}

#' Step 1: Fit overall repeated-measures LMM for one Experiment 2 panel
#'
#' Fits `log(value) ~ treatment * condition` with `random = ~ 1 | mouse_uid / islet_id`,
#' comparing homoscedastic (`m0`), condition-heteroscedastic (`m_het`), and
#' condition-heteroscedastic + AR(1) serial correlation (`m_ar1`) via REML LRT,
#' plus a nested Excel `block` sensitivity check (`m_block`).
#'
#' @param df_panel Tibble filtered to a single `figure_panel`.
#' @param panel_name Character scalar (`"Fig4H"`, `"Fig4J"`, or `"Fig4L"`).
#' @return A list of fitted models, LRT comparison, Type III ANOVA, and summary row.
fit_exp2_overall_panel <- function(df_panel, panel_name) {
  dat <- df_panel |>
    dplyr::mutate(
      cond_f = base::droplevels(condition),
      cond_num = base::as.integer(cond_f),
      mouse_uid = base::as.factor(mouse_uid),
      islet_id = base::as.factor(islet_id),
      block_id = base::interaction(mouse_uid, block, drop = TRUE)
    )

  ctrl <- nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)

  m0 <- nlme::lme(
    fixed = log_value ~ treatment * cond_f,
    random = ~ 1 | mouse_uid / islet_id,
    data = dat,
    method = "REML",
    control = ctrl
  )

  m_het <- nlme::lme(
    fixed = log_value ~ treatment * cond_f,
    random = ~ 1 | mouse_uid / islet_id,
    weights = nlme::varIdent(form = ~ 1 | cond_f),
    data = dat,
    method = "REML",
    control = ctrl
  )

  m_ar1 <- nlme::lme(
    fixed = log_value ~ treatment * cond_f,
    random = ~ 1 | mouse_uid / islet_id,
    weights = nlme::varIdent(form = ~ 1 | cond_f),
    correlation = nlme::corAR1(form = ~ cond_num | mouse_uid / islet_id),
    data = dat,
    method = "REML",
    control = ctrl
  )

  m_block <- base::tryCatch(
    nlme::lme(
      fixed = log_value ~ treatment * cond_f,
      random = ~ 1 | mouse_uid / block_id / islet_id,
      weights = nlme::varIdent(form = ~ 1 | cond_f),
      correlation = nlme::corAR1(form = ~ cond_num | mouse_uid / block_id / islet_id),
      data = dat,
      method = "REML",
      control = ctrl
    ),
    error = function(e) NULL
  )

  lrt_tbl <- stats::anova(m0, m_het, m_ar1)
  anova_iii <- stats::anova(m_ar1, type = "marginal")
  phi_est <- base::as.numeric(
    stats::coef(m_ar1$modelStruct$corStruct, unconstrained = FALSE)
  )

  summary_row <- tibble::tibble(
    figure_panel = panel_name,
    n_obs = base::nrow(dat),
    n_islets = dplyr::n_distinct(dat$islet_id),
    lrt_het_p = lrt_tbl$`p-value`[2],
    lrt_ar1_p = lrt_tbl$`p-value`[3],
    ar1_phi = phi_est,
    F_treatment = anova_iii["treatment", "F-value"],
    p_treatment = anova_iii["treatment", "p-value"],
    F_condition = anova_iii["cond_f", "F-value"],
    p_condition = anova_iii["cond_f", "p-value"],
    F_interaction = anova_iii["treatment:cond_f", "F-value"],
    p_interaction = anova_iii["treatment:cond_f", "p-value"],
    block_int_p = if (!base::is.null(m_block)) {
      stats::anova(m_block, type = "marginal")["treatment:cond_f", "p-value"]
    } else {
      NA_real_
    }
  )

  base::list(
    panel = panel_name,
    primary_fit = m_ar1,
    m0 = m0,
    m_het = m_het,
    m_block = m_block,
    lrt_tbl = lrt_tbl,
    anova_iii = anova_iii,
    summary_row = summary_row
  )
}

#' Step 2: Fit per-condition GRCBD models and compute mouse-adjusted values
#'
#' For each condition within a panel, fits `log(value) ~ treatment` with
#' `random = ~ 1 | mouse_uid` (adding `varIdent(~ 1 | treatment)` when REML LRT
#' `p < 0.05`), plus a `mouse:treatment` interaction sensitivity check (`df = 2`).
#' Computes back-transformed geometric means, ratios, 95% CIs, BH-adjusted p-values,
#' and per-condition BLUP, unweighted, and Mark's pooled mouse-adjusted values.
#'
#' @param df_panel Tibble filtered to a single `figure_panel`.
#' @param panel_name Character scalar (`"Fig4H"`, `"Fig4J"`, or `"Fig4L"`).
#' @return A list with `cond_summary`, `est_tbl`, and `adj_df`.
fit_exp2_by_condition <- function(df_panel, panel_name) {
  cond_levels <- base::levels(base::droplevels(df_panel$condition))
  ctrl <- nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)

  per_cond <- purrr::map(cond_levels, function(cl) {
    sub <- df_panel |>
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

    # Mouse x treatment interaction sensitivity check
    m_int <- base::tryCatch(
      if (use_het) {
        nlme::lme(
          fixed = log_value ~ treatment,
          random = ~ 1 | mouse_uid / treatment,
          weights = nlme::varIdent(form = ~ 1 | treatment),
          data = sub,
          method = "REML",
          control = ctrl
        )
      } else {
        nlme::lme(
          fixed = log_value ~ treatment,
          random = ~ 1 | mouse_uid / treatment,
          data = sub,
          method = "REML",
          control = ctrl
        )
      },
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

    # Mouse-adjusted values on original scale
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
      figure_panel = panel_name,
      condition = base::factor(cl, levels = cond_levels),
      dose_uM = sub$dose_uM[1],
      treatment = base::factor(c("DMSO", "NDNB25"), levels = c("DMSO", "NDNB25")),
      estimate = base::exp(c(beta0, beta0 + beta1)),
      ci_low = base::exp(c(beta0 - tcrit_m * se0, beta0 + beta1 - tcrit_m * se_nd)),
      ci_high = base::exp(c(beta0 + tcrit_m * se0, beta0 + beta1 + tcrit_m * se_nd))
    )

    srow <- tibble::tibble(
      figure_panel = panel_name,
      condition = base::factor(cl, levels = cond_levels),
      dose_uM = sub$dose_uM[1],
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
    panel = panel_name,
    cond_summary = cond_summary,
    est_tbl = est_tbl,
    adj_df = adj_df
  )
}

#' Step 3: Fit Fig4H IBMX dose-response slope analyses (log-log)
#'
#' Two-stage primary analysis: fits OLS `log(value) ~ log10(dose_uM)` per islet
#' to obtain each islet's slope (`d log(cAMP) / d log10(dose)`), then analyzes
#' islet slopes via GRCBD LMM (`slope ~ treatment`, `random = ~ 1 | mouse_uid`,
#' selecting `varIdent` via REML LRT). Also fits a one-stage joint random-slope
#' LMM and a quadratic curvature check.
#'
#' @param df_4h Tibble filtered to `Fig4H`.
#' @return A list with islet slopes tibble, GRCBD model, joint/quadratic models, and summary.
fit_exp2_fig4h_slopes <- function(df_4h) {
  dat <- df_4h |>
    dplyr::mutate(
      log10_dose = base::log10(dose_uM),
      log10_dose_c = log10_dose - base::log10(30),
      mouse_uid = base::as.factor(mouse_uid),
      islet_id = base::as.factor(islet_id)
    )

  islet_slopes <- dat |>
    dplyr::group_by(figure_panel, assay, sensor, mouse, mouse_uid, treatment, block, islet_id) |>
    dplyr::summarise(
      n_doses = dplyr::n(),
      slope = stats::coef(stats::lm(log_value ~ log10_dose_c))[2],
      intercept_30uM = stats::coef(stats::lm(log_value ~ log10_dose_c))[1],
      r_squared = base::summary(stats::lm(log_value ~ log10_dose_c))$r.squared,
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

  # One-stage joint random-slope LMM + quadratic curvature check
  m_joint <- nlme::lme(
    fixed = log_value ~ treatment * log10_dose_c,
    random = base::list(mouse_uid = ~ 1, islet_id = ~ log10_dose_c),
    data = dat,
    method = "REML",
    control = ctrl
  )
  m_quad <- nlme::lme(
    fixed = log_value ~ treatment * (log10_dose_c + base::I(log10_dose_c^2)),
    random = base::list(mouse_uid = ~ 1, islet_id = ~ log10_dose_c),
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

  # Mouse-adjusted islet slopes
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

  summary_row <- tibble::tibble(
    model = primary_name,
    slope_DMSO = beta0,
    pct_per_10x_DMSO = 100 * (base::exp(beta0) - 1),
    slope_NDNB25 = beta0 + beta1,
    pct_per_10x_NDNB25 = 100 * (base::exp(beta0 + beta1) - 1),
    diff_slope = beta1,
    ci_low = beta1 - tcrit_trt * se1,
    ci_high = beta1 + tcrit_trt * se1,
    df = df1,
    t_value = tval,
    p_value = pval,
    int_p = base::summary(m_int)$tTable["treatmentNDNB25", "p-value"],
    joint_diff = base::summary(m_joint)$tTable["treatmentNDNB25:log10_dose_c", "Value"],
    joint_p = base::summary(m_joint)$tTable["treatmentNDNB25:log10_dose_c", "p-value"],
    quad_int_p = base::summary(m_quad)$tTable["treatmentNDNB25:base::I(log10_dose_c^2)", "p-value"],
    icc_mouse = icc_mouse
  )

  base::list(
    slopes_adj = slopes_adj,
    primary_fit = primary_fit,
    m_int = m_int,
    m_joint = m_joint,
    m_quad = m_quad,
    est_tbl = est_tbl,
    summary_row = summary_row
  )
}

#' Plot Fig4H standalone LMM BLUP-adjusted log-log dose-response profile
#'
#' Both x-axis (`dose_uM`) and y-axis (`value_blup`) use `log10` scaling with
#' original-unit tick labels.
#'
#' @param cond_res Output list from `fit_exp2_by_condition()` for `Fig4H`.
#' @param slope_res Output list from `fit_exp2_fig4h_slopes()`.
#' @return A `ggplot` object.
plot_exp2_fig4h_blup_loglog <- function(cond_res, slope_res) {
  pal <- exp2_mouse_palette()
  sr <- slope_res$summary_row

  mouse_means <- cond_res$adj_df |>
    dplyr::group_by(mouse, treatment, dose_uM) |>
    dplyr::summarise(
      gm = base::exp(base::mean(base::log(value_blup))),
      .groups = "drop"
    )

  ggplot2::ggplot(
    cond_res$adj_df,
    ggplot2::aes(x = dose_uM, y = value_blup)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(color = mouse),
      position = ggplot2::position_jitter(width = 0.04, height = 0),
      alpha = 0.25,
      size = 1.2
    ) +
    ggplot2::geom_line(
      data = mouse_means,
      ggplot2::aes(y = gm, group = mouse, color = mouse),
      linewidth = 0.8,
      alpha = 0.85
    ) +
    ggplot2::geom_point(
      data = mouse_means,
      ggplot2::aes(y = gm, fill = mouse),
      shape = 21,
      color = "black",
      size = 2.6,
      stroke = 0.6
    ) +
    ggplot2::geom_line(
      data = cond_res$est_tbl,
      ggplot2::aes(y = estimate, group = treatment),
      linewidth = 1.0,
      color = "black"
    ) +
    ggplot2::geom_errorbar(
      data = cond_res$est_tbl,
      ggplot2::aes(y = estimate, ymin = ci_low, ymax = ci_high),
      width = 0.06,
      linewidth = 0.7,
      color = "black"
    ) +
    ggplot2::facet_wrap(~ treatment, nrow = 1) +
    ggplot2::scale_x_log10(
      breaks = c(3, 10, 30, 100, 300),
      labels = c("3", "10", "30", "100", "300")
    ) +
    ggplot2::scale_y_log10(
      breaks = c(1.0, 1.1, 1.2, 1.3, 1.4),
      labels = scales::label_number(accuracy = 0.1)
    ) +
    ggplot2::scale_color_manual(values = pal, name = "Mouse") +
    ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
    ggplot2::labs(
      title = "Fig4H: IBMX Dose-Response (LMM BLUP-Adjusted, Log-Log in Original Units)",
      subtitle = base::sprintf(
        "Slope: DMSO +%.1f%% vs NDNB25 +%.1f%% per 10x IBMX (diff = %.3f, df = %g, %s)",
        sr$pct_per_10x_DMSO, sr$pct_per_10x_NDNB25, sr$diff_slope,
        sr$df, format_p_label_exp2(sr$p_value)
      ),
      x = "IBMX Dose (uM, log10 scale)",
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

#' Plot standalone LMM BLUP-adjusted semi-log SuperPlot across conditions (Fig4J / Fig4L)
#'
#' Facets by inhibitor (`MP10`, `ITI`, `Rol`, `Cil`, `IBMX`) with `DMSO` vs `NDNB25`
#' inside each facet, on a `log10` y-axis labeled in original units.
#'
#' @param cond_res Output list from `fit_exp2_by_condition()`.
#' @param title Character plot title.
#' @param y_label Character y-axis label.
#' @return A `ggplot` object.
plot_exp2_inhibitor_blup_semilog <- function(cond_res, title, y_label) {
  pal <- exp2_mouse_palette()

  strip_labs <- cond_res$cond_summary |>
    dplyr::mutate(
      label = base::sprintf(
        "%s\nratio = %.3f (%s)",
        base::as.character(condition), ratio, format_p_label_exp2(p_adj_bh)
      )
    )
  lab_map <- stats::setNames(strip_labs$label, base::as.character(strip_labs$condition))

  mouse_means <- cond_res$adj_df |>
    dplyr::group_by(condition, mouse, treatment) |>
    dplyr::summarise(
      gm = base::exp(base::mean(base::log(value_blup))),
      .groups = "drop"
    )

  ggplot2::ggplot(
    cond_res$adj_df,
    ggplot2::aes(x = treatment, y = value_blup)
  ) +
    ggbeeswarm::geom_quasirandom(
      ggplot2::aes(color = mouse),
      width = 0.25,
      alpha = 0.35,
      size = 1.2
    ) +
    ggplot2::geom_line(
      data = mouse_means,
      ggplot2::aes(y = gm, group = mouse, color = mouse),
      linewidth = 0.8,
      alpha = 0.90
    ) +
    ggplot2::geom_point(
      data = mouse_means,
      ggplot2::aes(y = gm, fill = mouse),
      shape = 21,
      color = "black",
      size = 2.6,
      stroke = 0.6
    ) +
    ggplot2::geom_errorbar(
      data = cond_res$est_tbl,
      ggplot2::aes(y = estimate, ymin = ci_low, ymax = ci_high),
      width = 0.16,
      linewidth = 0.7,
      color = "black"
    ) +
    ggplot2::geom_crossbar(
      data = cond_res$est_tbl,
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
      title = title,
      subtitle = "Per-condition GRCBD LMM on log(value) (BH-adjusted p shown in strip labels; semi-log original units)",
      x = NULL,
      y = y_label
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      legend.position = "bottom",
      strip.background = ggplot2::element_rect(fill = "grey95"),
      strip.text = ggplot2::element_text(face = "bold", size = 8.2),
      axis.text.x = ggplot2::element_text(size = 8.5),
      plot.subtitle = ggplot2::element_text(size = 8.8, color = "grey25")
    )
}

#' Plot 4-way mouse-adjustment comparison across conditions for one Experiment 2 panel
#'
#' Compares `Raw`, `LMM BLUP-adjusted`, `Unweighted mouse-centered`, and
#' `Mark's pooled per-condition centering` across all 5 conditions (log-log for
#' `Fig4H`, semi-log for `Fig4J` and `Fig4L`).
#'
#' @param cond_res Output list from `fit_exp2_by_condition()`.
#' @param panel_name Character scalar (`"Fig4H"`, `"Fig4J"`, or `"Fig4L"`).
#' @param title Character title.
#' @param y_label Character y-axis label.
#' @return A `ggplot` object.
plot_exp2_norm_comparison <- function(cond_res, panel_name, title, y_label) {
  pal <- exp2_mouse_palette()
  is_dose <- base::identical(panel_name, "Fig4H")

  method_levels <- c(
    "Raw (unadjusted)",
    "LMM BLUP-adjusted",
    "Unweighted mouse-centered",
    "Mark's pooled (per condition)"
  )

  long_df <- cond_res$adj_df |>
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
        value_mark = "Mark's pooled (per condition)"
      ),
      method = base::factor(method, levels = method_levels)
    )

  if (is_dose) {
    mouse_means <- long_df |>
      dplyr::group_by(method, mouse, treatment, dose_uM) |>
      dplyr::summarise(
        gm = base::exp(base::mean(base::log(base::pmax(plot_val, 1e-9)))),
        .groups = "drop"
      )
    ggplot2::ggplot(
      long_df,
      ggplot2::aes(x = dose_uM, y = plot_val, color = mouse, linetype = treatment)
    ) +
      ggplot2::geom_point(
        position = ggplot2::position_jitter(width = 0.03, height = 0),
        alpha = 0.18,
        size = 0.9
      ) +
      ggplot2::geom_line(
        data = mouse_means,
        ggplot2::aes(y = gm, group = base::interaction(mouse, treatment)),
        linewidth = 0.85
      ) +
      ggplot2::geom_point(
        data = mouse_means,
        ggplot2::aes(y = gm, shape = treatment, fill = mouse),
        color = "black",
        size = 2.3
      ) +
      ggplot2::facet_wrap(~ method, nrow = 1) +
      ggplot2::scale_x_log10(
        breaks = c(3, 10, 30, 100, 300),
        labels = c("3", "10", "30", "100", "300")
      ) +
      ggplot2::scale_y_log10(labels = scales::label_number(accuracy = 0.1)) +
      ggplot2::scale_color_manual(values = pal, name = "Mouse") +
      ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
      ggplot2::scale_shape_manual(values = c(DMSO = 21, NDNB25 = 24), name = "Treatment") +
      ggplot2::scale_linetype_manual(values = c(DMSO = "solid", NDNB25 = "dashed"), name = "Treatment") +
      ggplot2::labs(
        title = title,
        subtitle = "Log-log scale in original units; solid/circle = DMSO, dashed/triangle = NDNB25",
        x = "IBMX Dose (uM, log10 scale)",
        y = y_label
      ) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(
        legend.position = "bottom",
        strip.background = ggplot2::element_rect(fill = "grey95"),
        strip.text = ggplot2::element_text(face = "bold", size = 8.8)
      )
  } else {
    mouse_means <- long_df |>
      dplyr::group_by(method, condition, mouse, treatment) |>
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
        alpha = 0.25,
        size = 0.9
      ) +
      ggplot2::geom_line(
        data = mouse_means,
        ggplot2::aes(y = gm, group = mouse, color = mouse),
        linewidth = 0.7
      ) +
      ggplot2::geom_point(
        data = mouse_means,
        ggplot2::aes(y = gm, fill = mouse),
        shape = 21,
        color = "black",
        size = 2.0
      ) +
      ggplot2::facet_grid(method ~ condition) +
      ggplot2::scale_y_log10(labels = scales::label_number(accuracy = 0.05)) +
      ggplot2::scale_color_manual(values = pal, name = "Mouse") +
      ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
      ggplot2::labs(
        title = title,
        subtitle = "Semi-log scale in original units across all 5 PDE inhibitors",
        x = NULL,
        y = y_label
      ) +
      ggplot2::theme_bw(base_size = 9.5) +
      ggplot2::theme(
        legend.position = "bottom",
        strip.background = ggplot2::element_rect(fill = "grey95"),
        strip.text = ggplot2::element_text(face = "bold", size = 8.2)
      )
  }
}

#' Plot Fig4H islet dose-response slopes (4-way SuperPlot and standalone BLUP PDF)
#'
#' @param slope_res Output list from `fit_exp2_fig4h_slopes()`.
#' @param standalone_blup Logical; if TRUE, returns only the standalone LMM BLUP panel.
#' @return A `ggplot` object.
plot_exp2_fig4h_slopes <- function(slope_res, standalone_blup = FALSE) {
  pal <- exp2_mouse_palette()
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
        title = "Fig4H: Islet Dose-Response Slope (LMM BLUP-Adjusted)",
        subtitle = base::sprintf(
          "%s\ndiff = %+.3f (95%% CI %+.3f to %+.3f), df = %g, %s",
          sr$model, sr$diff_slope, sr$ci_low, sr$ci_high,
          sr$df, format_p_label_exp2(sr$p_value)
        ),
        x = NULL,
        y = "Slope: d log(cAMP) / d log10(IBMX uM)"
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
        title = "Fig4H: Islet Dose-Response Slope (Raw vs. Mouse-Variation-Removed)",
        subtitle = base::sprintf(
          "%s: DMSO +%.1f%% vs NDNB25 +%.1f%% per 10x IBMX (diff = %.3f, df = %g, %s) | ICC(mouse) = %.1f%%",
          sr$model, sr$pct_per_10x_DMSO, sr$pct_per_10x_NDNB25,
          sr$diff_slope, sr$df, format_p_label_exp2(sr$p_value), 100 * sr$icc_mouse
        ),
        x = NULL,
        y = "Slope: d log(cAMP) / d log10(IBMX uM)"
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

#' Plot normalized residual diagnostics for overall Experiment 2 models
#'
#' @param overall_list Named list of outputs from `fit_exp2_overall_panel()`.
#' @return A `patchwork` ggplot object.
plot_exp2_diagnostics <- function(overall_list) {
  diag_df <- purrr::map_dfr(overall_list, function(res) {
    fit <- res$primary_fit
    tibble::tibble(
      panel = base::paste0(res$panel, " (log scale, AR1 + varIdent)"),
      fitted = base::as.numeric(stats::fitted(fit)),
      resid = base::as.numeric(stats::resid(fit, type = "normalized"))
    )
  })

  p_rf <- ggplot2::ggplot(diag_df, ggplot2::aes(x = fitted, y = resid)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
    ggplot2::geom_point(alpha = 0.25, size = 1.1, color = "#0072B2") +
    ggplot2::facet_wrap(~ panel, scales = "free_x", nrow = 1) +
    ggplot2::labs(
      title = "Normalized Residuals vs. Fitted Values",
      x = "Fitted log(value)",
      y = "Normalized residual"
    ) +
    ggplot2::theme_bw(base_size = 10.5)

  p_qq <- ggplot2::ggplot(diag_df, ggplot2::aes(sample = resid)) +
    ggplot2::stat_qq(alpha = 0.35, size = 1.1, color = "#0072B2") +
    ggplot2::stat_qq_line(color = "#D55E00", linewidth = 0.7) +
    ggplot2::facet_wrap(~ panel, nrow = 1) +
    ggplot2::labs(
      title = "Normal Q-Q Plot of Normalized Residuals",
      x = "Theoretical quantiles",
      y = "Sample quantiles"
    ) +
    ggplot2::theme_bw(base_size = 10.5)

  patchwork::wrap_plots(p_rf, p_qq, ncol = 1)
}

#' Export tidy CSV of raw and per-condition mouse-adjusted values
#'
#' @param adj_df Tibble from `fit_exp2_by_condition()$adj_df`.
#' @param path Character output path.
#' @return Invisibly returns the exported tibble.
write_exp2_blup_csv <- function(adj_df, path) {
  out_df <- adj_df |>
    dplyr::select(
      figure_panel, assay, sensor, mouse, mouse_uid, treatment,
      block, islet_id, condition, dose_uM, u_mouse,
      value_raw, value_blup, value_unweighted, value_mark
    )
  readr::write_csv(out_df, path)
  base::invisible(out_df)
}

#' Export tidy CSV of Fig4H islet dose-response slopes
#'
#' @param slopes_adj Tibble from `fit_exp2_fig4h_slopes()$slopes_adj`.
#' @param path Character output path.
#' @return Invisibly returns the exported tibble.
write_exp2_slopes_csv <- function(slopes_adj, path) {
  out_df <- slopes_adj |>
    dplyr::select(
      figure_panel, assay, sensor, mouse, mouse_uid, treatment,
      block, islet_id, n_doses, intercept_30uM, r_squared, u_mouse,
      slope_raw, slope_blup, slope_unweighted, slope_mark
    )
  readr::write_csv(out_df, path)
  base::invisible(out_df)
}
