#' Run Experiment 3 (Fig4F) Full 3-Step Repeated-Measures Analysis (Mirroring Experiment 2)
#'
#' Executes:
#' - Step 1: Overall repeated-measures GRCBD (`log(value) ~ treatment * condition`)
#' - Step 2: Per-glucose-dose GRCBD (`2.8`, `8`, `16.7` mM) with BH-adjusted p-values
#' - Step 3: Glucose dose-response slope (`log10(glucose_mM)`), dip/rebound segments,
#'   and quadratic curvature analysis
#' Writes vector BLUP PDFs and comparison PNGs to `NDNB25/figures/`, and tidy
#' CSVs to `NDNB25/data/`.

base::source("NDNB25/R/exp3_helpers.R")

fig_dir <- "NDNB25/figures"
if (!base::dir.exists(fig_dir)) {
  base::dir.create(fig_dir, recursive = TRUE)
}

exp3 <- load_exp3_data("NDNB25/data/exp3.rds")
overall_res <- fit_exp3_overall(exp3)
dose_res <- fit_exp3_by_dose(exp3)
slope_res <- fit_exp3_glucose_slopes(exp3)

base::cat("\n=== STEP 1: OVERALL REPEATED-MEASURES MODEL (Fig4F) ===\n")
base::print(overall_res$summary_row, width = Inf)

base::cat("\n=== STEP 2: PER-DOSE GRCBD MODELS (n = 154 ISLETS) ===\n")
base::print(dose_res$cond_summary, width = Inf)

base::cat("\n=== STEP 3: GLUCOSE DOSE-RESPONSE SLOPE & CURVATURE SUMMARY ===\n")
base::print(slope_res$summary_row, width = Inf)

# Standalone log-log LMM BLUP vector PDF (mirroring exp2_fig4h_blup.pdf)
p_loglog <- plot_exp3_blup_loglog(dose_res, slope_res)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_blup.pdf"), p_loglog, width = 8.2, height = 4.6)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_profile.png"), p_loglog, width = 8.2, height = 4.6, dpi = 300)

# Per-dose semi-log BLUP SuperPlot
p_by_dose <- plot_exp3_blup_superplot(dose_res)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_by_dose_blup.pdf"), p_by_dose, width = 8.5, height = 4.6)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_blup.png"), p_by_dose, width = 8.5, height = 4.6, dpi = 300)

# 4-way normalization comparison + slope plots + diagnostics
p_comp <- plot_exp3_norm_comparison(dose_res)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_superplot.png"), p_comp, width = 9.5, height = 8.5, dpi = 300)

p_slope_comp <- plot_exp3_slopes(slope_res, standalone_blup = FALSE)
p_slope_blup <- plot_exp3_slopes(slope_res, standalone_blup = TRUE)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_slope_superplot.png"), p_slope_comp, width = 12, height = 4.6, dpi = 300)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_slope_blup.pdf"), p_slope_blup, width = 5.4, height = 4.6)

p_diag <- plot_exp3_diagnostics(overall_res)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_diagnostics.png"), p_diag, width = 9.5, height = 4.2, dpi = 300)

# Tidy CSV exports
write_exp3_blup_csv(dose_res$adj_df, "NDNB25/data/exp3_fig4f_blup.csv")
write_exp3_slopes_csv(slope_res$slopes_adj, "NDNB25/data/exp3_fig4f_slopes.csv")

base::cat("\nSaved Experiment 3 PDFs/PNGs to", fig_dir, "and CSVs to NDNB25/data\n")
