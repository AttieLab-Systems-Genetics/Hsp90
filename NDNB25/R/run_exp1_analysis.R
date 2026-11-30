#' Run Experiment 1 Mixed-Effects Analysis and Export Individual PNG Plots
#'
#' Executes the complete Experiment 1 analysis on `NDNB25/data/exp1.rds`,
#' prints model summaries, and writes individual PNG figures to `NDNB25/figures/`.

base::source("NDNB25/R/exp1_helpers.R")

fig_dir <- "NDNB25/figures"
if (!base::dir.exists(fig_dir)) {
  base::dir.create(fig_dir, recursive = TRUE)
}

exp1 <- load_exp1_data("NDNB25/data/exp1.rds")
mouse_sum <- summarize_exp1_mouse(exp1)

panels <- c("Fig4B", "Fig4C", "Fig4E")
res_list <- purrr::set_names(panels) |>
  purrr::map(function(p) {
    fit_exp1_panel_models(dplyr::filter(exp1, figure_panel == p), p)
  })

adj_list <- purrr::set_names(panels) |>
  purrr::map(function(p) {
    compute_mouse_adjusted(dplyr::filter(exp1, figure_panel == p), res_list[[p]])
  })

summary_tbl <- purrr::map_dfr(res_list, "summary_row")
base::cat("\n=== PRIMARY MODEL SUMMARY ===\n")
base::print(summary_tbl, width = Inf)

base::cat("\n=== FIG4B HURDLE SUMMARY ===\n")
base::print(res_list$Fig4B$hurdle$cmh)
base::print(base::summary(res_list$Fig4B$hurdle$gam_bin)$p.table)
base::print(base::summary(res_list$Fig4B$hurdle$m_pos)$tTable)

base::cat("\n=== FIG4C RAW-SCALE COMPARISON ===\n")
base::print(base::summary(res_list$Fig4C$raw_comp)$tTable)

base::cat("\n=== BLOCK SENSITIVITY CHECK ===\n")
for (p in panels) {
  mb <- res_list[[p]]$m_block
  if (!base::is.null(mb)) {
    base::cat("---", p, "---\n")
    base::print(base::summary(mb)$tTable)
  }
}

# Generate and save individual PNG plots
p_4b <- plot_panel_superplot(
  adj_df = adj_list$Fig4B,
  panel_res = res_list$Fig4B,
  title = "Fig4B: Ca2+ Duty Cycle (Raw vs. Mouse-Variation-Removed)",
  y_label = "Ca2+ Duty Cycle (proportion)",
  include_mark = TRUE
)
ggplot2::ggsave(
  filename = base::file.path(fig_dir, "exp1_fig4b_superplot.png"),
  plot = p_4b, width = 12, height = 4.6, dpi = 300
)

p_4c <- plot_panel_superplot(
  adj_df = adj_list$Fig4C,
  panel_res = res_list$Fig4C,
  title = "Fig4C: Ca2+ Oscillation Period (Analyzed on log Scale, Displayed in Original Units)",
  y_label = "Ca2+ Oscillation Period (original units, log10 axis)",
  include_mark = TRUE
)
ggplot2::ggsave(
  filename = base::file.path(fig_dir, "exp1_fig4c_superplot.png"),
  plot = p_4c, width = 12, height = 4.6, dpi = 300
)

p_4e <- plot_panel_superplot(
  adj_df = adj_list$Fig4E,
  panel_res = res_list$Fig4E,
  title = "Fig4E: cAMP 8G EPAC Sensor (Raw vs. Mouse-Variation-Removed)",
  y_label = "cAMP 8G EPAC Ratio",
  include_mark = TRUE
)
ggplot2::ggsave(
  filename = base::file.path(fig_dir, "exp1_fig4e_superplot.png"),
  plot = p_4e, width = 12, height = 4.6, dpi = 300
)

p_paired <- plot_paired_mouse_summary(mouse_sum)
ggplot2::ggsave(
  filename = base::file.path(fig_dir, "exp1_paired_mouse_profiles.png"),
  plot = p_paired, width = 10.5, height = 4.2, dpi = 300
)

p_hurdle <- plot_fig4b_hurdle(
  df_4b = dplyr::filter(exp1, figure_panel == "Fig4B"),
  res_4b = res_list$Fig4B
)
ggplot2::ggsave(
  filename = base::file.path(fig_dir, "exp1_fig4b_hurdle.png"),
  plot = p_hurdle, width = 10, height = 4.6, dpi = 300
)

p_diag <- plot_exp1_diagnostics(res_list)
ggplot2::ggsave(
  filename = base::file.path(fig_dir, "exp1_diagnostics.png"),
  plot = p_diag, width = 10.5, height = 6.5, dpi = 300
)

# Standalone LMM BLUP-adjusted PNGs (2nd panel of each SuperPlot) + CSV exports
blup_specs <- tibble::tibble(
  panel = c("Fig4B", "Fig4C", "Fig4E"),
  stem = c("exp1_fig4b_blup", "exp1_fig4c_blup", "exp1_fig4e_blup"),
  title = c(
    "Fig4B: Ca2+ Duty Cycle (LMM BLUP-Adjusted)",
    "Fig4C: Ca2+ Oscillation Period (LMM BLUP-Adjusted)",
    "Fig4E: cAMP 8G EPAC Sensor (LMM BLUP-Adjusted)"
  ),
  y_label = c(
    "Ca2+ Duty Cycle (proportion)",
    "Ca2+ Oscillation Period (original units, log10 axis)",
    "cAMP 8G EPAC Ratio"
  )
)

for (i in base::seq_len(base::nrow(blup_specs))) {
  p_code <- blup_specs$panel[i]
  p_blup <- plot_panel_blup(
    adj_df = adj_list[[p_code]],
    panel_res = res_list[[p_code]],
    title = blup_specs$title[i],
    y_label = blup_specs$y_label[i]
  )
  ggplot2::ggsave(
    filename = base::file.path(fig_dir, base::paste0(blup_specs$stem[i], ".pdf")),
    plot = p_blup, width = 5.4, height = 4.6
  )
  write_blup_plot_csv(
    adj_df = adj_list[[p_code]],
    path = base::file.path("NDNB25/data", base::paste0(blup_specs$stem[i], ".csv"))
  )
}

base::cat("\nSaved 6 PNG plots and 3 BLUP PDFs to", fig_dir, "and 3 BLUP CSV files to NDNB25/data\n")
