#' Experiment 1 Analysis and Visualization Helpers
#'
#' Modular helper functions for analyzing HSP90beta Experiment 1
#' (`Fig4B`: Ca2+ duty cycle, `Fig4C`: Ca2+ oscillation period,
#' `Fig4E`: cAMP 8G EPAC sensor) using mixed-effects models (`nlme`)
#' and color-coded SuperPlots (`ggplot2`, `ggbeeswarm`, `patchwork`).

#' Colorblind-safe Okabe-Ito palette for up to 6 mice
#'
#' @return Named character vector of hex colors for `M1` through `M6`.
exp1_mouse_palette <- function() {
  c(
    M1 = "#E69F00",
    M2 = "#56B4E9",
    M3 = "#009E73",
    M4 = "#D55E00",
    M5 = "#0072B2",
    M6 = "#CC79A7"
  )
}

#' Load and validate Experiment 1 tidy dataset
#'
#' @param path Character path to `exp1.rds`.
#' @return A tibble containing validated Experiment 1 measurements.
load_exp1_data <- function(path) {
  df <- base::readRDS(path)
  req_cols <- c(
    "figure_panel", "assay", "mouse", "mouse_uid",
    "date", "treatment", "block", "islet_id", "value"
  )
  missing_cols <- base::setdiff(req_cols, base::names(df))
  if (base::length(missing_cols) > 0L) {
    base::stop(
      "Missing expected columns in exp1.rds: ",
      base::paste(missing_cols, collapse = ", ")
    )
  }
  df |>
    dplyr::mutate(
      treatment = stats::relevel(base::as.factor(treatment), ref = "DMSO"),
      mouse = base::factor(mouse, levels = base::paste0("M", 1:6))
    )
}

#' Summarize Experiment 1 data by mouse and treatment
#'
#' @param df Data frame for one or more panels of Experiment 1.
#' @return A list with `by_mouse_trt` (cell summaries) and `paired` (per-mouse paired contrasts).
summarize_exp1_mouse <- function(df) {
  by_mouse_trt <- df |>
    dplyr::group_by(figure_panel, assay, mouse, mouse_uid, date, treatment) |>
    dplyr::summarise(
      n = dplyr::n(),
      n_zero = base::sum(value == 0, na.rm = TRUE),
      pct_oscillating = 100 * base::mean(value > 0, na.rm = TRUE),
      mean = base::mean(value, na.rm = TRUE),
      sd = stats::sd(value, na.rm = TRUE),
      median = stats::median(value, na.rm = TRUE),
      geom_mean = dplyr::if_else(
        base::all(value > 0, na.rm = TRUE),
        base::exp(base::mean(base::log(value), na.rm = TRUE)),
        NA_real_
      ),
      mean_log = dplyr::if_else(
        base::all(value > 0, na.rm = TRUE),
        base::mean(base::log(value), na.rm = TRUE),
        NA_real_
      ),
      .groups = "drop"
    )

  paired <- by_mouse_trt |>
    dplyr::select(
      figure_panel, assay, mouse, mouse_uid, date,
      treatment, n, mean, geom_mean, mean_log, pct_oscillating
    ) |>
    tidyr::pivot_wider(
      names_from = treatment,
      values_from = c(n, mean, geom_mean, mean_log, pct_oscillating)
    ) |>
    dplyr::mutate(
      diff_mean = mean_NDNB25 - mean_DMSO,
      ratio_geom = geom_mean_NDNB25 / geom_mean_DMSO,
      diff_log = mean_log_NDNB25 - mean_log_DMSO,
      diff_pct_osc = pct_oscillating_NDNB25 - pct_oscillating_DMSO
    )

  base::list(by_mouse_trt = by_mouse_trt, paired = paired)
}

#' Fit GRCBD mixed-effects models and sensitivity checks for one panel
#'
#' Treats `islet_id` as the experimental unit of replication within `mouse_uid`
#' (Generalized Randomized Complete Block Design, GRCBD). Fits:
#' - Primary additive random-block models: `m_ri` (`random = ~ 1 | mouse_uid`)
#'   and `m_ri_het` (adding `weights = nlme::varIdent(form = ~ 1 | treatment)`),
#'   selecting heteroscedastic vs. homoscedastic via REML LRT (`p < 0.05`).
#' - Mouse-by-treatment interaction sensitivity models: `m_int` and `m_int_het`
#'   (`random = ~ 1 | mouse_uid / treatment`), testing treatment-effect
#'   heterogeneity across mice and population-of-mice inference (`df = m - 1`).
#' - Block-sensitivity model: `m_block` (`random = ~ 1 | mouse_uid / block_id`).
#' For `Fig4C`, modeling is performed on `log(value)` with back-transformed
#' summaries in original units. For `Fig4B`, also fits a two-part hurdle analysis.
#'
#' @param df_panel Tibble filtered to a single `figure_panel`.
#' @param panel_name Character scalar (`"Fig4B"`, `"Fig4C"`, or `"Fig4E"`).
#' @return A list of fitted models, LRTs, variance components, and tidy summaries.
fit_exp1_panel_models <- function(df_panel, panel_name) {
  is_log <- base::identical(panel_name, "Fig4C")
  dat <- df_panel |>
    dplyr::mutate(
      y = if (is_log) base::log(value) else value,
      mouse_uid = base::as.factor(mouse_uid),
      block_id = base::interaction(mouse_uid, treatment, block, drop = TRUE)
    )

  ctrl <- nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)

  # Primary GRCBD additive random-block models (islet = experimental unit)
  m_ri <- nlme::lme(
    fixed = y ~ treatment,
    random = ~ 1 | mouse_uid,
    data = dat,
    method = "REML",
    control = ctrl
  )

  m_ri_het <- nlme::lme(
    fixed = y ~ treatment,
    random = ~ 1 | mouse_uid,
    weights = nlme::varIdent(form = ~ 1 | treatment),
    data = dat,
    method = "REML",
    control = ctrl
  )

  # Interaction sensitivity models (random mouse x treatment)
  m_int <- nlme::lme(
    fixed = y ~ treatment,
    random = ~ 1 | mouse_uid / treatment,
    data = dat,
    method = "REML",
    control = ctrl
  )

  m_int_het <- nlme::lme(
    fixed = y ~ treatment,
    random = ~ 1 | mouse_uid / treatment,
    weights = nlme::varIdent(form = ~ 1 | treatment),
    data = dat,
    method = "REML",
    control = ctrl
  )

  m_block <- base::tryCatch(
    nlme::lme(
      fixed = y ~ treatment,
      random = ~ 1 | mouse_uid / block_id,
      data = dat,
      method = "REML",
      control = ctrl
    ),
    error = function(e) NULL
  )

  lrt_het <- stats::anova(m_ri, m_ri_het)
  het_p <- lrt_het$`p-value`[2]
  use_het <- !base::is.na(het_p) && het_p < 0.05
  primary_fit <- if (use_het) m_ri_het else m_ri
  primary_name <- if (use_het) {
    "GRCBD LMM (heteroscedastic)"
  } else {
    "GRCBD LMM (homoscedastic)"
  }

  # Interaction model matching heteroscedasticity choice
  int_fit <- if (use_het) m_int_het else m_int
  lrt_mt <- stats::anova(primary_fit, int_fit)
  lrt_mt_p <- lrt_mt$`p-value`[2]
  int_tt <- base::summary(int_fit)$tTable

  # Mouse-level paired summary tests (descriptive benchmark)
  ms <- summarize_exp1_mouse(dat)$paired
  if (is_log) {
    paired_t <- stats::t.test(ms$mean_log_NDNB25, ms$mean_log_DMSO, paired = TRUE)
    wilcox_p <- stats::wilcox.test(
      ms$mean_log_NDNB25, ms$mean_log_DMSO, paired = TRUE, exact = TRUE
    )
  } else {
    paired_t <- stats::t.test(ms$mean_NDNB25, ms$mean_DMSO, paired = TRUE)
    wilcox_p <- stats::wilcox.test(
      ms$mean_NDNB25, ms$mean_DMSO, paired = TRUE, exact = TRUE
    )
  }

  # Extract marginal means and contrasts in original units
  tt <- base::summary(primary_fit)$tTable
  beta0 <- tt["(Intercept)", "Value"]
  se0 <- tt["(Intercept)", "Std.Error"]
  beta1 <- tt["treatmentNDNB25", "Value"]
  se1 <- tt["treatmentNDNB25", "Std.Error"]
  df1 <- tt["treatmentNDNB25", "DF"]
  tval <- tt["treatmentNDNB25", "t-value"]
  pval <- tt["treatmentNDNB25", "p-value"]

  vcov_mat <- stats::vcov(primary_fit)
  mean_dmso_link <- beta0
  se_dmso_link <- se0
  mean_nd_link <- beta0 + beta1
  se_nd_link <- base::sqrt(
    vcov_mat[1, 1] + vcov_mat[2, 2] + 2 * vcov_mat[1, 2]
  )
  tcrit_trt <- stats::qt(0.975, df = df1)
  n_mice <- base::nlevels(dat$mouse_uid)
  tcrit_mean <- stats::qt(0.975, df = n_mice - 1)

  if (is_log) {
    est_tbl <- tibble::tibble(
      treatment = base::factor(c("DMSO", "NDNB25"), levels = c("DMSO", "NDNB25")),
      estimate = base::exp(c(mean_dmso_link, mean_nd_link)),
      ci_low = base::exp(c(
        mean_dmso_link - tcrit_mean * se_dmso_link,
        mean_nd_link - tcrit_mean * se_nd_link
      )),
      ci_high = base::exp(c(
        mean_dmso_link + tcrit_mean * se_dmso_link,
        mean_nd_link + tcrit_mean * se_nd_link
      ))
    )
    effect_est <- base::exp(beta1)
    effect_ci_low <- base::exp(beta1 - tcrit_trt * se1)
    effect_ci_high <- base::exp(beta1 + tcrit_trt * se1)
    effect_type <- "Geometric mean ratio (NDNB25 / DMSO)"
  } else {
    est_tbl <- tibble::tibble(
      treatment = base::factor(c("DMSO", "NDNB25"), levels = c("DMSO", "NDNB25")),
      estimate = c(mean_dmso_link, mean_nd_link),
      ci_low = c(
        mean_dmso_link - tcrit_mean * se_dmso_link,
        mean_nd_link - tcrit_mean * se_nd_link
      ),
      ci_high = c(
        mean_dmso_link + tcrit_mean * se_dmso_link,
        mean_nd_link + tcrit_mean * se_nd_link
      )
    )
    effect_est <- beta1
    effect_ci_low <- beta1 - tcrit_trt * se1
    effect_ci_high <- beta1 + tcrit_trt * se1
    effect_type <- "Mean difference (NDNB25 - DMSO)"
  }

  # Variance components & ICC from primary GRCBD model
  vc <- nlme::VarCorr(primary_fit)
  var_mouse <- base::as.numeric(vc[1, "Variance"])
  var_resid <- base::as.numeric(vc[2, "Variance"])
  icc_mouse <- var_mouse / (var_mouse + var_resid)

  # Mouse x treatment SD from interaction model
  vc_int <- nlme::VarCorr(int_fit)
  sd_mt <- base::as.numeric(vc_int[4, "StdDev"])

  # Panel-specific extras
  hurdle <- NULL
  if (base::identical(panel_name, "Fig4B")) {
    dat_h <- dat |>
      dplyr::mutate(oscillating = base::as.integer(value > 0))
    tab_3d <- base::table(
      treatment = dat_h$treatment,
      oscillating = base::factor(dat_h$oscillating, levels = c(1, 0)),
      mouse = dat_h$mouse_uid
    )
    cmh <- stats::mantelhaen.test(tab_3d)
    gam_bin <- mgcv::gam(
      oscillating ~ treatment + s(mouse_uid, bs = "re"),
      family = stats::binomial(),
      data = dat_h,
      method = "REML"
    )
    dat_pos <- dat_h |> dplyr::filter(value > 0)
    m_pos <- nlme::lme(
      fixed = value ~ treatment,
      random = ~ 1 | mouse_uid,
      data = dat_pos,
      method = "REML",
      control = ctrl
    )
    hurdle <- base::list(
      cmh = cmh,
      gam_bin = gam_bin,
      m_pos = m_pos,
      dat_pos = dat_pos
    )
  }

  raw_comp <- NULL
  if (base::identical(panel_name, "Fig4C")) {
    raw_comp <- nlme::lme(
      fixed = value ~ treatment,
      random = ~ 1 | mouse_uid,
      weights = nlme::varIdent(form = ~ 1 | treatment),
      data = dat,
      method = "REML",
      control = ctrl
    )
  }

  base::list(
    panel = panel_name,
    is_log = is_log,
    primary_name = primary_name,
    primary_fit = primary_fit,
    m_ri = m_ri,
    m_ri_het = m_ri_het,
    m_int = m_int,
    m_int_het = m_int_het,
    int_fit = int_fit,
    m_block = m_block,
    lrt_het = lrt_het,
    lrt_mt = lrt_mt,
    paired_t = paired_t,
    wilcox = wilcox_p,
    est_tbl = est_tbl,
    summary_row = tibble::tibble(
      figure_panel = panel_name,
      scale = if (is_log) "log(value) [back-transformed]" else "original",
      model = primary_name,
      effect_type = effect_type,
      estimate = effect_est,
      ci_low = effect_ci_low,
      ci_high = effect_ci_high,
      df = df1,
      t_value = tval,
      p_value = pval,
      int_df = int_tt["treatmentNDNB25", "DF"],
      int_p = int_tt["treatmentNDNB25", "p-value"],
      paired_t_p = paired_t$p.value,
      lrt_mt_p = lrt_mt_p,
      lrt_het_p = het_p,
      sd_mouse = base::sqrt(var_mouse),
      sd_resid_dmso = base::sqrt(var_resid),
      sd_mouse_trt = sd_mt,
      icc_mouse = icc_mouse
    ),
    hurdle = hurdle,
    raw_comp = raw_comp
  )
}

#' Compute mouse-variation-removed values on the original measurement scale
#'
#' Computes four versions of each islet observation:
#' - `value_raw`: unmodified measurement
#' - `value_blup`: LMM mouse random intercept (`u_i`) subtracted on the modeling
#'   scale (`y - u_i`, back-transformed via `exp(log(y) - u_i)` for `Fig4C`)
#' - `value_unweighted`: unweighted mean of mouse's `DMSO` and `NDNB25` means
#'   removed and grand unweighted mean added back (multiplicative on `Fig4C`)
#' - `value_mark`: Mark Keller's pooled mouse-mean subtraction
#'   `(islet - mean(all islets in mouse)) + mean(all mice)` on the original scale
#'
#' @param df_panel Tibble for a single `figure_panel`.
#' @param panel_res Output list from `fit_exp1_panel_models()`.
#' @return Tibble with original and adjusted value columns plus mouse BLUP `u_mouse`.
compute_mouse_adjusted <- function(df_panel, panel_res) {
  is_log <- panel_res$is_log
  re_mouse <- nlme::ranef(panel_res$primary_fit, level = 1)
  blup_df <- tibble::tibble(
    mouse_uid = base::rownames(re_mouse),
    u_mouse = base::as.numeric(re_mouse[, 1])
  )

  # Unweighted mouse baseline (equal weight to DMSO and NDNB25 means)
  mouse_trt_means <- df_panel |>
    dplyr::mutate(y = if (is_log) base::log(value) else value) |>
    dplyr::group_by(mouse_uid, treatment) |>
    dplyr::summarise(cell_mean = base::mean(y, na.rm = TRUE), .groups = "drop") |>
    dplyr::group_by(mouse_uid) |>
    dplyr::summarise(unweighted_mouse_mean = base::mean(cell_mean), .groups = "drop")
  grand_unweighted <- base::mean(mouse_trt_means$unweighted_mouse_mean)

  # Mark Keller's pooled mouse-mean formula on original units
  mark_mouse <- df_panel |>
    dplyr::group_by(mouse_uid) |>
    dplyr::summarise(pooled_mouse_mean = base::mean(value, na.rm = TRUE), .groups = "drop")
  grand_mark <- base::mean(mark_mouse$pooled_mouse_mean)

  df_panel |>
    dplyr::left_join(blup_df, by = "mouse_uid") |>
    dplyr::left_join(mouse_trt_means, by = "mouse_uid") |>
    dplyr::left_join(mark_mouse, by = "mouse_uid") |>
    dplyr::mutate(
      value_raw = value,
      value_blup = if (is_log) {
        base::exp(base::log(value) - u_mouse)
      } else {
        value - u_mouse
      },
      value_unweighted = if (is_log) {
        base::exp(base::log(value) - unweighted_mouse_mean + grand_unweighted)
      } else {
        value - unweighted_mouse_mean + grand_unweighted
      },
      value_mark = (value - pooled_mouse_mean) + grand_mark
    )
}

#' Format a p-value concisely for plot annotations
#'
#' @param p Numeric p-value.
#' @return Character string such as `"p = 0.0031"` or `"p < 0.0001"`.
format_p_label <- function(p) {
  if (base::is.na(p)) return("p = NA")
  if (p < 0.0001) return("p < 0.0001")
  base::sprintf("p = %.4f", p)
}

#' Create a side-by-side SuperPlot comparing Raw vs. Mouse-Adjusted values
#'
#' Displays individual islets colored by `mouse`, paired mouse means connected
#' across `DMSO` and `NDNB25`, and LMM marginal means +/- 95% CI in original units.
#'
#' @param adj_df Tibble from `compute_mouse_adjusted()`.
#' @param panel_res Output list from `fit_exp1_panel_models()`.
#' @param title Character title for the figure.
#' @param y_label Character y-axis label in original units.
#' @param include_mark Logical; if TRUE, includes Mark's pooled centering panel.
#' @return A `ggplot` object.
plot_panel_superplot <- function(adj_df,
                                 panel_res,
                                 title,
                                 y_label,
                                 include_mark = TRUE) {
  pal <- exp1_mouse_palette()
  sr <- panel_res$summary_row

  method_levels <- c(
    "Raw (unadjusted)",
    "LMM BLUP-adjusted",
    "Unweighted mouse-centered"
  )
  cols_to_pivot <- c("value_raw", "value_blup", "value_unweighted")
  if (include_mark) {
    method_levels <- c(method_levels, "Mark's pooled mouse-centered")
    cols_to_pivot <- c(cols_to_pivot, "value_mark")
  }

  long_df <- adj_df |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(cols_to_pivot),
      names_to = "method_key",
      values_to = "plot_val"
    ) |>
    dplyr::mutate(
      method = dplyr::recode(
        method_key,
        value_raw = "Raw (unadjusted)",
        value_blup = "LMM BLUP-adjusted",
        value_unweighted = "Unweighted mouse-centered",
        value_mark = "Mark's pooled mouse-centered"
      ),
      method = base::factor(method, levels = method_levels)
    )

  mouse_means <- long_df |>
    dplyr::group_by(method, mouse, treatment) |>
    dplyr::summarise(
      m_val = if (panel_res$is_log) {
        base::exp(base::mean(base::log(base::pmax(plot_val, 1e-9)), na.rm = TRUE))
      } else {
        base::mean(plot_val, na.rm = TRUE)
      },
      .groups = "drop"
    )

  est_overlay <- tidyr::crossing(
    method = base::factor(method_levels, levels = method_levels),
    panel_res$est_tbl
  )

  subtitle_txt <- if (panel_res$is_log) {
    base::sprintf(
      "%s on log scale (shown in original units): ratio = %.2f (95%% CI %.2f-%.2f), df = %g, %s | ICC(mouse) = %.1f%%",
      sr$model, sr$estimate, sr$ci_low, sr$ci_high,
      sr$df, format_p_label(sr$p_value), 100 * sr$icc_mouse
    )
  } else {
    base::sprintf(
      "%s: diff = %+.3f (95%% CI %+.3f to %+.3f), df = %g, %s | ICC(mouse) = %.1f%%",
      sr$model, sr$estimate, sr$ci_low, sr$ci_high,
      sr$df, format_p_label(sr$p_value), 100 * sr$icc_mouse
    )
  }

  p <- ggplot2::ggplot(
    long_df,
    ggplot2::aes(x = treatment, y = plot_val)
  ) +
    ggbeeswarm::geom_quasirandom(
      ggplot2::aes(color = mouse),
      width = 0.25,
      alpha = 0.40,
      size = 1.5
    ) +
    ggplot2::geom_line(
      data = mouse_means,
      ggplot2::aes(y = m_val, group = mouse, color = mouse),
      linewidth = 0.85,
      alpha = 0.90
    ) +
    ggplot2::geom_point(
      data = mouse_means,
      ggplot2::aes(y = m_val, fill = mouse),
      shape = 21,
      color = "black",
      size = 3.0,
      stroke = 0.7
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
      title = title,
      subtitle = subtitle_txt,
      x = NULL,
      y = y_label
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      strip.background = ggplot2::element_rect(fill = "grey95"),
      strip.text = ggplot2::element_text(face = "bold", size = 9.5),
      plot.subtitle = ggplot2::element_text(size = 9.5, color = "grey25")
    )

  if (panel_res$is_log) {
    p <- p + ggplot2::scale_y_log10(
      breaks = c(0.5, 1, 2, 4, 8, 12),
      labels = scales::label_number(accuracy = 0.1)
    )
  }

  p
}

#' Create a standalone LMM BLUP-adjusted SuperPlot for one panel
#'
#' Produces the standalone version of the 2nd panel (`LMM BLUP-adjusted`) from
#' `plot_panel_superplot()`, showing individual islets colored by `mouse`,
#' paired mouse means connected across `DMSO` and `NDNB25`, and LMM marginal
#' means +/- 95% CI in original units (log10 y-axis for `Fig4C`).
#'
#' @param adj_df Tibble from `compute_mouse_adjusted()`.
#' @param panel_res Output list from `fit_exp1_panel_models()`.
#' @param title Character title for the figure.
#' @param y_label Character y-axis label in original units.
#' @return A `ggplot` object.
plot_panel_blup <- function(adj_df, panel_res, title, y_label) {
  pal <- exp1_mouse_palette()
  sr <- panel_res$summary_row

  mouse_means <- adj_df |>
    dplyr::group_by(mouse, treatment) |>
    dplyr::summarise(
      m_val = if (panel_res$is_log) {
        base::exp(base::mean(base::log(base::pmax(value_blup, 1e-9)), na.rm = TRUE))
      } else {
        base::mean(value_blup, na.rm = TRUE)
      },
      .groups = "drop"
    )

  subtitle_txt <- if (panel_res$is_log) {
    base::sprintf(
      "%s (log scale, original units)\nratio = %.2f (95%% CI %.2f-%.2f), df = %g, %s",
      sr$model, sr$estimate, sr$ci_low, sr$ci_high,
      sr$df, format_p_label(sr$p_value)
    )
  } else {
    base::sprintf(
      "%s\ndiff = %+.3f (95%% CI %+.3f to %+.3f), df = %g, %s",
      sr$model, sr$estimate, sr$ci_low, sr$ci_high,
      sr$df, format_p_label(sr$p_value)
    )
  }

  p <- ggplot2::ggplot(
    adj_df,
    ggplot2::aes(x = treatment, y = value_blup)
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
      linewidth = 0.9,
      alpha = 0.90
    ) +
    ggplot2::geom_point(
      data = mouse_means,
      ggplot2::aes(y = m_val, fill = mouse),
      shape = 21,
      color = "black",
      size = 3.2,
      stroke = 0.7
    ) +
    ggplot2::geom_errorbar(
      data = panel_res$est_tbl,
      ggplot2::aes(y = estimate, ymin = ci_low, ymax = ci_high),
      width = 0.14,
      linewidth = 0.8,
      color = "black"
    ) +
    ggplot2::geom_crossbar(
      data = panel_res$est_tbl,
      ggplot2::aes(y = estimate, ymin = estimate, ymax = estimate),
      width = 0.30,
      linewidth = 0.7,
      color = "black"
    ) +
    ggplot2::scale_color_manual(values = pal, name = "Mouse") +
    ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
    ggplot2::labs(
      title = title,
      subtitle = subtitle_txt,
      x = NULL,
      y = y_label
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      plot.subtitle = ggplot2::element_text(size = 8.8, color = "grey25")
    )

  if (panel_res$is_log) {
    p <- p + ggplot2::scale_y_log10(
      breaks = c(0.5, 1, 2, 4, 8, 12),
      labels = scales::label_number(accuracy = 0.1)
    )
  }

  p
}

#' Export tidy CSV of raw and mouse-adjusted plot data for one panel
#'
#' @param adj_df Tibble from `compute_mouse_adjusted()`.
#' @param path Character output path for the CSV file.
#' @return Invisibly returns the exported tibble.
write_blup_plot_csv <- function(adj_df, path) {
  out_df <- adj_df |>
    dplyr::select(
      figure_panel, assay, mouse, mouse_uid, date, treatment,
      block, islet_id, u_mouse,
      value_raw, value_blup, value_unweighted, value_mark
    )
  readr::write_csv(out_df, path)
  base::invisible(out_df)
}

#' Plot paired mouse reaction norms across all three Experiment 1 panels
#'
#' @param mouse_sum Output list from `summarize_exp1_mouse()`.
#' @return A `patchwork` ggplot object.
plot_paired_mouse_summary <- function(mouse_sum) {
  pal <- exp1_mouse_palette()
  df_m <- mouse_sum$by_mouse_trt |>
    dplyr::mutate(
      plot_mean = dplyr::if_else(figure_panel == "Fig4C", geom_mean, mean)
    )

  make_one <- function(panel_code, panel_title, y_lab, use_log = FALSE, show_leg = FALSE) {
    sub <- dplyr::filter(df_m, figure_panel == panel_code)
    p <- ggplot2::ggplot(
      sub,
      ggplot2::aes(x = treatment, y = plot_mean, group = mouse, color = mouse)
    ) +
      ggplot2::geom_line(linewidth = 1.0, show.legend = show_leg) +
      ggplot2::geom_point(
        ggplot2::aes(fill = mouse),
        shape = 21,
        color = "black",
        size = 3.2,
        stroke = 0.7,
        show.legend = show_leg
      ) +
      ggplot2::scale_color_manual(values = pal, name = "Mouse", drop = FALSE) +
      ggplot2::scale_fill_manual(values = pal, name = "Mouse", drop = FALSE) +
      ggplot2::labs(title = panel_title, x = NULL, y = y_lab) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 10)
      )
    if (use_log) {
      p <- p + ggplot2::scale_y_log10(
        breaks = c(1.0, 1.5, 2.0, 2.5, 3.0),
        labels = scales::label_number(accuracy = 0.1)
      )
    }
    p
  }

  p1 <- make_one("Fig4B", "Fig4B: Ca2+ Duty Cycle\n(arithmetic mouse mean)", "Duty cycle (proportion)", show_leg = FALSE)
  p2 <- make_one("Fig4C", "Fig4C: Ca2+ Period\n(geometric mean, log scale)", "Period (original units, log10 axis)", use_log = TRUE, show_leg = FALSE)
  p3 <- make_one("Fig4E", "Fig4E: cAMP 8G EPAC\n(arithmetic mouse mean)", "cAMP EPAC ratio", show_leg = TRUE)

  patchwork::wrap_plots(p1, p2, p3, ncol = 3, guides = "collect") +
    patchwork::plot_annotation(
      title = "Mouse-Level Paired Treatment Profiles (Experiment 1)",
      subtitle = "Each line connects the DMSO and NDNB25 mouse summary within one biological replicate"
    ) &
    ggplot2::theme(legend.position = "bottom")
}

#' Plot Fig4B two-part hurdle summary: % non-oscillating islets and DC > 0 SuperPlot
#'
#' @param df_4b Tibble for `Fig4B`.
#' @param res_4b Output list from `fit_exp1_panel_models()` for `Fig4B`.
#' @return A `patchwork` ggplot object.
plot_fig4b_hurdle <- function(df_4b, res_4b) {
  pal <- exp1_mouse_palette()

  pct_zero_df <- df_4b |>
    dplyr::group_by(mouse, treatment) |>
    dplyr::summarise(
      pct_zero = 100 * base::mean(value == 0),
      n = dplyr::n(),
      .groups = "drop"
    )

  p_zero <- ggplot2::ggplot(
    pct_zero_df,
    ggplot2::aes(x = treatment, y = pct_zero, group = mouse, color = mouse)
  ) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_point(
      ggplot2::aes(fill = mouse),
      shape = 21,
      color = "black",
      size = 3.2
    ) +
    ggplot2::scale_color_manual(values = pal, name = "Mouse") +
    ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
    ggplot2::labs(
      title = "Part 1: Non-Oscillating Islets (DC = 0)",
      subtitle = base::sprintf(
        "CMH stratified %s (1/162 DMSO vs 24/145 NDNB25)",
        format_p_label(res_4b$hurdle$cmh$p.value)
      ),
      x = NULL,
      y = "% Non-oscillating islets"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")

  pos_df <- res_4b$hurdle$dat_pos
  re_pos <- nlme::ranef(res_4b$hurdle$m_pos, level = 1)
  blup_pos <- tibble::tibble(
    mouse_uid = base::rownames(re_pos),
    u_mouse = base::as.numeric(re_pos[, 1])
  )
  pos_df <- pos_df |>
    dplyr::left_join(blup_pos, by = "mouse_uid") |>
    dplyr::mutate(value_blup = value - u_mouse)

  pos_means <- pos_df |>
    dplyr::group_by(mouse, treatment) |>
    dplyr::summarise(m_val = base::mean(value_blup), .groups = "drop")

  tt_pos <- base::summary(res_4b$hurdle$m_pos)$tTable
  p_pos <- ggplot2::ggplot(
    pos_df,
    ggplot2::aes(x = treatment, y = value_blup)
  ) +
    ggbeeswarm::geom_quasirandom(
      ggplot2::aes(color = mouse),
      width = 0.25,
      alpha = 0.40,
      size = 1.5
    ) +
    ggplot2::geom_line(
      data = pos_means,
      ggplot2::aes(y = m_val, group = mouse, color = mouse),
      linewidth = 0.9
    ) +
    ggplot2::geom_point(
      data = pos_means,
      ggplot2::aes(y = m_val, fill = mouse),
      shape = 21,
      color = "black",
      size = 3.0
    ) +
    ggplot2::scale_color_manual(values = pal, name = "Mouse") +
    ggplot2::scale_fill_manual(values = pal, name = "Mouse") +
    ggplot2::labs(
      title = "Part 2: Duty Cycle Given Oscillating (DC > 0, BLUP-Adjusted)",
      subtitle = base::sprintf(
        "GRCBD LMM: diff = %+.3f, df = %g, %s",
        tt_pos["treatmentNDNB25", "Value"],
        tt_pos["treatmentNDNB25", "DF"],
        format_p_label(tt_pos["treatmentNDNB25", "p-value"])
      ),
      x = NULL,
      y = "Ca2+ Duty Cycle (BLUP-adjusted)"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")

  patchwork::wrap_plots(p_zero, p_pos, ncol = 2, guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

#' Plot model diagnostics (residuals vs fitted and normal QQ) for all panels
#'
#' @param res_list Named list of outputs from `fit_exp1_panel_models()`.
#' @return A `ggplot` object.
plot_exp1_diagnostics <- function(res_list) {
  diag_df <- purrr::map_dfr(res_list, function(res) {
    fit <- res$primary_fit
    tibble::tibble(
      panel = base::paste0(
        res$panel,
        if (res$is_log) " (log scale)" else " (original scale)"
      ),
      fitted = base::as.numeric(stats::fitted(fit)),
      resid = base::as.numeric(stats::resid(fit, type = "normalized"))
    )
  })

  p_rf <- ggplot2::ggplot(diag_df, ggplot2::aes(x = fitted, y = resid)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
    ggplot2::geom_point(alpha = 0.35, size = 1.3, color = "#0072B2") +
    ggplot2::facet_wrap(~ panel, scales = "free_x", nrow = 1) +
    ggplot2::labs(
      title = "Normalized Residuals vs. Fitted Values",
      x = "Fitted value (modeling scale)",
      y = "Normalized residual"
    ) +
    ggplot2::theme_bw(base_size = 10.5)

  p_qq <- ggplot2::ggplot(diag_df, ggplot2::aes(sample = resid)) +
    ggplot2::stat_qq(alpha = 0.45, size = 1.3, color = "#0072B2") +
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
