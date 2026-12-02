#' Run Experiment 3 (Fig4F) Mixed-Effects Analysis and Export Figures & CSV
#'
#' Executes overall repeated-measures and per-dose GRCBD analyses on
#' `NDNB25/data/exp3.rds`, runs a sensitivity check retaining the 14 duplicate
#' `M3 DMSO` rows, writes `NDNB25/figures/exp3_fig4f_blup.pdf` (plus comparison
#' and diagnostic PNGs), and exports `NDNB25/data/exp3_fig4f_blup.csv`.

base::source("NDNB25/R/read_exp3_data.R")
base::source("NDNB25/R/exp3_helpers.R")

fig_dir <- "NDNB25/figures"
if (!base::dir.exists(fig_dir)) {
  base::dir.create(fig_dir, recursive = TRUE)
}

exp3 <- load_exp3_data("NDNB25/data/exp3.rds")
overall_res <- fit_exp3_overall(exp3)
dose_res <- fit_exp3_by_dose(exp3)

# Sensitivity check retaining the 14 exact duplicate M3 DMSO rows
exp3_with_dups <- read_exp3_data(drop_duplicates = FALSE) |>
  dplyr::mutate(log_value = base::log(value))
dose_res_dups <- fit_exp3_by_dose(exp3_with_dups)

base::cat("\n=== STEP 1: OVERALL REPEATED-MEASURES MODEL (Fig4F) ===\n")
base::print(overall_res$summary_row, width = Inf)

base::cat("\n=== STEP 2: PER-DOSE GRCBD MODELS (DEDUPLICATED, n = 164 ISLETS) ===\n")
base::print(dose_res$cond_summary, width = Inf)

base::cat("\n=== SENSITIVITY CHECK: RETAINING 14 DUPLICATE M3 DMSO ROWS (n = 178 ISLETS) ===\n")
base::print(dose_res_dups$cond_summary, width = Inf)

# Save figures & CSV
p_blup <- plot_exp3_blup_superplot(dose_res)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_blup.pdf"), p_blup, width = 8.5, height = 4.6)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_blup.png"), p_blup, width = 8.5, height = 4.6, dpi = 300)

p_comp <- plot_exp3_norm_comparison(dose_res)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_fig4f_superplot.png"), p_comp, width = 9.5, height = 8.5, dpi = 300)

p_diag <- plot_exp3_diagnostics(overall_res)
ggplot2::ggsave(base::file.path(fig_dir, "exp3_diagnostics.png"), p_diag, width = 9.5, height = 4.2, dpi = 300)

write_exp3_blup_csv(dose_res$adj_df, "NDNB25/data/exp3_fig4f_blup.csv")

base::cat("\nSaved Fig4F BLUP PDF/PNGs to", fig_dir, "and exp3_fig4f_blup.csv to NDNB25/data\n")
