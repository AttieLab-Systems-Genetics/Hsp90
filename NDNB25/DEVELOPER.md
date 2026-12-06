# NDNB25 Developer Guide

Technical reference for maintaining, extending, and verifying the `NDNB25` R and Quarto analysis pipeline. For a scientist-oriented overview of the experiments and statistical concepts, see [README.md](README.md) and [chats/analysis.md](chats/analysis.md).

---

## 1. Pipeline Architecture

```text
NDNB25/data/*.xlsx
   │
   ├── R/read_hsp90_data.R   ──▶ data/exp1.{rds,csv}, data/exp2.{rds,csv}
   └── R/read_exp3_data.R    ──▶ data/exp3.{rds,csv}
                                       │
        ┌──────────────────────────────┼──────────────────────────────┐
        ▼                              ▼                              ▼
  R/exp1_helpers.R              R/exp2_helpers.R               R/exp3_helpers.R
  R/run_exp1_analysis.R         R/run_exp2_analysis.R          R/run_exp3_analysis.R
  doc/exp1_analysis.qmd         doc/exp2_analysis.qmd          doc/exp3_analysis.qmd
        │                              │                              │
        └──────────────────────────────┴──────────────────────────────┘
                                       ▼
        figures/exp{1,2,3}_*_blup.pdf (vector PDFs) & *.png (300 dpi)
        data/exp{1,2,3}_*_{blup,slopes}.csv (tidy plot exports)
        doc/exp{1,2,3}_analysis.{html,pdf} & doc/analysis{1,2,3}.md
```

---

## 2. R Script & Helper Inventory

All R scripts use explicit `pkg::func()` namespacing and `roxygen2` function headers.

### Data Extractors

- **`R/read_hsp90_data.R`**: Parses Sheets 1–6 of `Individual mouse data for Fig4 B C E H J and L panels.xlsx`, normalizes header quirks (non-breaking spaces, stray underscores, treatment aliases `N25`/`ND25` → `NDNB25`), verifies `All` summary columns against pooled mouse columns, assigns panel-scoped `mouse_uid` and vertical `block` indices, and writes `data/exp1.{rds,csv}` and `data/exp2.{rds,csv}`.
- **`R/read_exp3_data.R`**: Parses columns `A–J` of the revised `Fig4F` workbook (`sent mark-Copy of cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx`), assigns mice vertically from Column A Excel serial dates (ignoring non-numeric text labels such as `f001`/`f003`), runs an automated duplicate-triplet integrity check, and writes `data/exp3.{rds,csv}`.

### Modeling & Visualization Helpers

| File | Key Functions | Responsibility |
| :--- | :--- | :--- |
| **`R/exp1_helpers.R`** | `load_exp1_data()`, `summarize_exp1_mouse()`, `fit_exp1_panel_models()`, `compute_mouse_adjusted()`, `plot_panel_superplot()`, `plot_panel_blup()`, `plot_paired_mouse_summary()`, `plot_fig4b_hurdle()`, `plot_exp1_diagnostics()`, `write_blup_plot_csv()` | Single-measurement GRCBD LMMs (`Fig4B`, `Fig4C` on `log`, `Fig4E`), `Fig4B` two-part hurdle (`stats::mantelhaen.test` + `mgcv::gam` + `DC > 0` LMM), 4-way normalization SuperPlots, standalone BLUP vector PDFs, and CSV exports. |
| **`R/exp2_helpers.R`** | `load_exp2_data()`, `fit_exp2_overall_panel()`, `fit_exp2_by_condition()`, `fit_exp2_fig4h_slopes()`, `plot_exp2_fig4h_blup_loglog()`, `plot_exp2_inhibitor_blup_semilog()`, `plot_exp2_norm_comparison()`, `plot_exp2_fig4h_slopes()`, `plot_exp2_diagnostics()`, `write_exp2_blup_csv()`, `write_exp2_slopes_csv()` | 3-step repeated-measures GRCBD (`Fig4H`, `Fig4J`, `Fig4L`) on `log(value)`, Type III marginal F-tests, per-condition BH-adjusted GRCBD models, `Fig4H` `log10(dose_uM)` slope & curvature models, log-log/semi-log BLUP PDFs, and CSV exports. |
| **`R/exp3_helpers.R`** | `load_exp3_data()`, `fit_exp3_overall()`, `fit_exp3_by_dose()`, `fit_exp3_glucose_slopes()`, `plot_exp3_blup_loglog()`, `plot_exp3_blup_superplot()`, `plot_exp3_norm_comparison()`, `plot_exp3_slopes()`, `plot_exp3_diagnostics()`, `write_exp3_blup_csv()`, `write_exp3_slopes_csv()` | 3-step repeated-measures GRCBD for `Fig4F` (`2.8`, `8`, `16.7` mM glucose) on `log(value)`, per-dose BH-adjusted models, `log10(glucose_mM)` linear slope, quadratic curvature, and dip/rebound segment models, log-log & semi-log BLUP PDFs, and CSV exports. |

---

## 3. Coding & Statistical Conventions

- **Mixed-Effects Engine (`nlme::lme` via REML):**
  - Always pass `nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)` for reliable convergence across heteroscedastic and `corAR1` fits.
  - Select `weights = nlme::varIdent(...)` and `correlation = nlme::corAR1(...)` empirically via REML likelihood-ratio tests (`stats::anova(m0, m1)`, threshold $p < 0.05$).
  - Report Step 1 ANOVA tables using `stats::anova(fit, type = "marginal")`; note that the highest-order `treatment:condition` interaction is identical under Type III marginal and Type I sequential ANOVA (pure interaction).
- **BLUP Mouse-Baseline Removal:**
  - Extract mouse random intercepts with `nlme::ranef(fit, level = 1)`.
  - Original scale: `value_blup = value - u_mouse`. Log scale: `value_blup = exp(log(value) - u_mouse)`.
- **Vectorization & Namespacing:**
  - Use explicit `pkg::func()` prefixes in all helper functions; avoid attaching packages inside helpers.
  - Keep formatting helpers vectorized (e.g., `dplyr::case_when()` rather than scalar `if`) so they work safely inside `dplyr::mutate()`.
- **Plot Aesthetics:**
  - Colorblind-safe Okabe–Ito palette (`M1`–`M6`) consistent across all panels.
  - Display log-analyzed panels in **original units** on `scale_y_log10()` (and `scale_x_log10()` for log-log dose-response curves `Fig4H` and `Fig4F`).

---

## 4. Git Hygiene & Data Privacy

The repository root `.gitignore` excludes `data/`, `doc/`, `plots/`, and `*.html`. Keep this boundary strict:

- **Commit to GitHub:** `README.md`, `DEVELOPER.md`, `R/*.R`, and methodology-only docs in `chats/`.
- **Keep local / uncommitted:** Raw `.xlsx` files, extracted `exp{1,2,3}.{rds,csv}`, BLUP/slope `.csv` exports, empirical result summaries (`doc/analysis{1,2,3}.md`), and Quarto reports (`doc/exp{1,2,3}_analysis.{qmd,html,pdf}`).

---

## 5. Verification & Build Commands

Run all commands from the repository root (`Hsp90/`). Note that Quarto files live inside `NDNB25/doc/` and reference `../R/`, `../data/`, and `../figures/` via relative paths.

```bash
# 1. Re-extract tidy datasets
Rscript NDNB25/R/read_hsp90_data.R
Rscript NDNB25/R/read_exp3_data.R

# 2. Verify modeling scripts, PDFs, PNGs, and CSV exports
Rscript NDNB25/R/run_exp1_analysis.R
Rscript NDNB25/R/run_exp2_analysis.R
Rscript NDNB25/R/run_exp3_analysis.R

# 3. Render self-contained HTML and xelatex PDF reports
for q in exp1_analysis exp2_analysis exp3_analysis; do
  quarto render "NDNB25/doc/${q}.qmd" --to html
  quarto render "NDNB25/doc/${q}.qmd" --to pdf
done
```

### Dependencies

- **R packages:** `tidyverse`, `readxl`, `nlme`, `mgcv`, `ggbeeswarm`, `patchwork`, `scales`, `knitr`
- **Document tooling:** `quarto` (≥ 1.6), `pandoc`, and `xelatex` (TeX Live / TinyTeX)
