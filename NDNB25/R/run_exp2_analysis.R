#' Run Experiment 2 Mixed-Effects Analysis and Export Figures & CSVs
#'
#' Executes all three steps of the Experiment 2 analysis on `NDNB25/data/exp2.rds`,
#' prints model summaries, writes comparison PNGs and standalone BLUP vector PDFs
#' to `NDNB25/figures/`, and exports tidy plot CSVs to `NDNB25/data/`.

base::source("NDNB25/R/exp2_helpers.R")

fig_dir <- "NDNB25/figures"
if (!base::dir.exists(fig_dir)) {
  base::dir.create(fig_dir, recursive = TRUE)
}

exp2 <- load_exp2_data("NDNB25/data/exp2.rds")
panels <- c("Fig4H", "Fig4J", "Fig4L")

overall_list <- purrr::set_names(panels) |>
  purrr::map(function(p) {
    fit_exp2_overall_panel(dplyr::filter(exp2, figure_panel == p), p)
  })

cond_list <- purrr::set_names(panels) |>
  purrr::map(function(p) {
    fit_exp2_by_condition(dplyr::filter(exp2, figure_panel == p), p)
  })

slope_4h <- fit_exp2_fig4h_slopes(dplyr::filter(exp2, figure_panel == "Fig4H"))

base::cat("\n=== STEP 1: OVERALL REPEATED-MEASURES MODELS ===\n")
base::print(purrr::map_dfr(overall_list, "summary_row"), width = Inf)

base::cat("\n=== STEP 2: PER-CONDITION GRCBD MODELS ===\n")
base::print(purrr::map_dfr(cond_list, "cond_summary"), n = Inf, width = Inf)

base::cat("\n=== STEP 3: FIG4H DOSE-RESPONSE SLOPE SUMMARY ===\n")
base::print(slope_4h$summary_row, width = Inf)

# Standalone LMM BLUP vector PDFs + comparison PNGs + tidy CSVs
p_4h_blup <- plot_exp2_fig4h_blup_loglog(cond_list$Fig4H, slope_4h)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4h_blup.pdf"), p_4h_blup, width = 8.2, height = 4.6)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4h_profile.png"), p_4h_blup, width = 8.2, height = 4.6, dpi = 300)

p_4j_blup <- plot_exp2_inhibitor_blup_semilog(
  cond_list$Fig4J,
  title = "Fig4J: PDE Inhibitors (EPAC Sensor, LMM BLUP-Adjusted)",
  y_label = "cAMP EPAC Ratio (original units, log10 scale)"
)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4j_blup.pdf"), p_4j_blup, width = 10.5, height = 4.6)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4j_profile.png"), p_4j_blup, width = 10.5, height = 4.6, dpi = 300)

p_4l_blup <- plot_exp2_inhibitor_blup_semilog(
  cond_list$Fig4L,
  title = "Fig4L: PDE Inhibitors (Lyn-AKAR4 Sensor, LMM BLUP-Adjusted)",
  y_label = "PKA Lyn-AKAR4 Ratio (original units, log10 scale)"
)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4l_blup.pdf"), p_4l_blup, width = 10.5, height = 4.6)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4l_profile.png"), p_4l_blup, width = 10.5, height = 4.6, dpi = 300)

p_4h_comp <- plot_exp2_norm_comparison(
  cond_list$Fig4H, "Fig4H",
  title = "Fig4H: IBMX Dose-Response (Raw vs. Mouse-Variation-Removed)",
  y_label = "cAMP EPAC Ratio (original units, log10 scale)"
)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4h_superplot.png"), p_4h_comp, width = 12, height = 4.6, dpi = 300)

p_4j_comp <- plot_exp2_norm_comparison(
  cond_list$Fig4J, "Fig4J",
  title = "Fig4J: PDE Inhibitors EPAC (Raw vs. Mouse-Variation-Removed)",
  y_label = "cAMP EPAC Ratio (original units, log10 scale)"
)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4j_superplot.png"), p_4j_comp, width = 11, height = 8.5, dpi = 300)

p_4l_comp <- plot_exp2_norm_comparison(
  cond_list$Fig4L, "Fig4L",
  title = "Fig4L: PDE Inhibitors Lyn-AKAR4 (Raw vs. Mouse-Variation-Removed)",
  y_label = "PKA Lyn-AKAR4 Ratio (original units, log10 scale)"
)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4l_superplot.png"), p_4l_comp, width = 11, height = 8.5, dpi = 300)

p_4h_slope_comp <- plot_exp2_fig4h_slopes(slope_4h, standalone_blup = FALSE)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4h_slope_superplot.png"), p_4h_slope_comp, width = 12, height = 4.6, dpi = 300)

p_4h_slope_blup <- plot_exp2_fig4h_slopes(slope_4h, standalone_blup = TRUE)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_fig4h_slope_blup.pdf"), p_4h_slope_blup, width = 5.4, height = 4.6)

p_diag <- plot_exp2_diagnostics(overall_list)
ggplot2::ggsave(base::file.path(fig_dir, "exp2_diagnostics.png"), p_diag, width = 10.5, height = 6.5, dpi = 300)

# Tidy CSV data exports
write_exp2_blup_csv(cond_list$Fig4H$adj_df, "NDNB25/data/exp2_fig4h_blup.csv")
write_exp2_blup_csv(cond_list$Fig4J$adj_df, "NDNB25/data/exp2_fig4j_blup.csv")
write_exp2_blup_csv(cond_list$Fig4L$adj_df, "NDNB25/data/exp2_fig4l_blup.csv")
write_exp2_slopes_csv(slope_4h$slopes_adj, "NDNB25/data/exp2_fig4h_slopes.csv")

base::cat("\nSaved Experiment 2 PNGs/PDFs to", fig_dir, "and 4 CSVs to NDNB25/data\n")
