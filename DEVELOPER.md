# Hsp90 Developer Guide

Technical reference for maintaining, extending, and verifying the `Hsp90` R and Quarto analysis pipelines across both study subfolders:

- **[`GTT/`](GTT/README.md)** — *In vivo* glucose tolerance test (GTT) data consolidation, plotting, and PowerPoint generation (`B6` and `NZO` NDNB25 studies).
- **[`NDNB25/`](NDNB25/README.md)** — Mouse islet Ca²⁺ and cAMP/PKA mixed-effects modeling, BLUP visualizations, and Quarto HTML/PDF reports (Figure 4 panels `B`, `C`, `E`, `F`, `H`, `J`, and `L`).

---

## 1. Repository Layout & Privacy Boundary

The root `.gitignore` excludes `data/`, `doc/`, `plots/`, `previous/`, `*.html`, and `*.pptx`. Maintain a strict separation between public methodology/code and private local data/results:

| Subfolder / File | Tracked in Git? | Purpose |
| :--- | :---: | :--- |
| `README.md`, `DEVELOPER.md`, `AGENTS.md` | Yes | Repository entry points, developer guide, and AI-assistant conventions |
| `GTT/chats/`, `GTT/R/`, `GTT/README.md` | Yes | GTT prompt history (`power_point.md`, `update_data.md`) and R scripts (`create_master.R`, `Hsp90_GTT.R`) |
| `NDNB25/chats/`, `NDNB25/R/`, `NDNB25/README.md` | Yes | Unified statistical framework (`chats/analysis.md`), per-experiment specs (`analysis{1,2,3}.md`, `data_design.md`, `read_data.md`), and modular R pipeline |
| `*/data/` | No (local) | Raw `.xlsx` workbooks, tidy `.rds`/`.csv` datasets, and BLUP/slope `.csv` exports |
| `*/doc/`, `GTT/plots/`, `GTT/previous/` | No (local) | Empirical result summaries (`doc/analysis{1,2,3}.md`), Quarto reports (`doc/exp{1,2,3}_analysis.{qmd,html,pdf}`), presentations, and archived outputs |
| `NDNB25/figures/` | Local outputs | Vector BLUP PDFs (`*_blup.pdf`) and 300-dpi comparison/diagnostic PNGs |

---

## 2. `GTT/` Pipeline

- **`GTT/R/create_master.R`** (prompted via `GTT/chats/update_data.md`): Consolidates updated `B6` and `NZO` Excel source files in `GTT/data/` into the master Excel workbook.
- **`GTT/R/Hsp90_GTT.R`** (prompted via `GTT/chats/power_point.md`): Generates GTT figures in `GTT/plots/` and builds the Quarto/PowerPoint presentation (`presentation.qmd` / `.pptx`).

---

## 3. `NDNB25/` Pipeline Architecture

```mermaid
flowchart TD
    xlsx["NDNB25/data/*.xlsx"]
    r12["R/read_hsp90_data.R"]
    r3["R/read_exp3_data.R"]
    d1["data/exp1.rds and exp1.csv"]
    d2["data/exp2.rds and exp2.csv"]
    d3["data/exp3.rds and exp3.csv"]
    e1["R/exp1_helpers.R + run_exp1_analysis.R + doc/exp1_analysis.qmd"]
    e2["R/exp2_helpers.R + run_exp2_analysis.R + doc/exp2_analysis.qmd"]
    e3["R/exp3_helpers.R + run_exp3_analysis.R + doc/exp3_analysis.qmd"]
    figs["figures/*_blup.pdf and *.png"]
    csvs["data/*_blup.csv and *_slopes.csv"]
    docs["doc/exp1..3_analysis.html/pdf and doc/analysis1..3.md"]

    xlsx --> r12
    xlsx --> r3
    r12 --> d1
    r12 --> d2
    r3 --> d3
    d1 --> e1
    d2 --> e2
    d3 --> e3
    e1 --> figs
    e1 --> csvs
    e1 --> docs
    e2 --> figs
    e2 --> csvs
    e2 --> docs
    e3 --> figs
    e3 --> csvs
    e3 --> docs
```

### `NDNB25/R/` Module Inventory

| Script | Key Functions | Responsibility |
| :--- | :--- | :--- |
| **`read_hsp90_data.R`** | Workbook parser (Sheets 1–6) | Normalizes header quirks (non-breaking spaces, stray underscores, `N25`/`ND25` → `NDNB25`), verifies `All` columns against pooled mouse columns, assigns panel-scoped `mouse_uid` and vertical `block` indices, and writes `exp1.{rds,csv}` and `exp2.{rds,csv}`. |
| **`read_exp3_data.R`** | `read_exp3_data()` | Reads cols `A–J` of the revised `Fig4F` workbook, assigns mice from Column A Excel serial dates (ignoring non-numeric labels like `f001`/`f003`), checks for zero duplicate triplets, and writes `exp3.{rds,csv}`. |
| **`exp1_helpers.R`** | `load_exp1_data()`, `summarize_exp1_mouse()`, `fit_exp1_panel_models()`, `compute_mouse_adjusted()`, `plot_panel_superplot()`, `plot_panel_blup()`, `plot_paired_mouse_summary()`, `plot_fig4b_hurdle()`, `plot_exp1_diagnostics()`, `write_blup_plot_csv()` | Single-measurement GRCBD LMMs (`Fig4B`, `Fig4C` on `log`, `Fig4E`), `Fig4B` two-part hurdle (`stats::mantelhaen.test` + `mgcv::gam` + `DC > 0` LMM), 4-way normalization SuperPlots, standalone BLUP vector PDFs, and CSV exports. |
| **`exp2_helpers.R`** | `load_exp2_data()`, `fit_exp2_overall_panel()`, `fit_exp2_by_condition()`, `fit_exp2_fig4h_slopes()`, `plot_exp2_fig4h_blup_loglog()`, `plot_exp2_inhibitor_blup_semilog()`, `plot_exp2_norm_comparison()`, `plot_exp2_fig4h_slopes()`, `plot_exp2_diagnostics()`, `write_exp2_blup_csv()`, `write_exp2_slopes_csv()` | 3-step repeated-measures GRCBD (`Fig4H`, `Fig4J`, `Fig4L`) on `log(value)`, Type III marginal F-tests, per-condition BH-adjusted GRCBD models, `Fig4H` `log10(dose_uM)` slope & curvature models, log-log/semi-log BLUP PDFs, and CSV exports. |
| **`exp3_helpers.R`** | `load_exp3_data()`, `fit_exp3_overall()`, `fit_exp3_by_dose()`, `fit_exp3_glucose_slopes()`, `plot_exp3_blup_loglog()`, `plot_exp3_blup_superplot()`, `plot_exp3_norm_comparison()`, `plot_exp3_slopes()`, `plot_exp3_diagnostics()`, `write_exp3_blup_csv()`, `write_exp3_slopes_csv()` | 3-step repeated-measures GRCBD for `Fig4F` (`2.8`, `8`, `16.7` mM glucose) on `log(value)`, per-dose BH-adjusted models, `log10(glucose_mM)` linear slope, quadratic curvature, and dip/rebound segment models, log-log & semi-log BLUP PDFs, and CSV exports. |

---

## 4. Coding & Statistical Conventions

- **Explicit Namespacing & Documentation:** Use explicit `pkg::func()` prefixes across all R helper functions (avoid attaching packages inside helpers) and document functions with `roxygen2` tags.
- **Mixed-Effects Modeling (`nlme::lme` via REML):**
  - Pass `nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)` for reliable convergence across heteroscedastic and `corAR1` fits.
  - Select `weights = nlme::varIdent(...)` and `correlation = nlme::corAR1(...)` empirically via REML likelihood-ratio tests (`stats::anova(m0, m1)`, threshold $p < 0.05$).
  - Report Step 1 overall F-tests using `stats::anova(fit, type = "marginal")`; the highest-order `treatment:condition` interaction is identical under Type III marginal and Type I sequential ANOVA (pure interaction).
- **BLUP Mouse-Baseline Removal:** Extract mouse random intercepts via `nlme::ranef(fit, level = 1)`. Compute `value - u_mouse` on the original scale or `exp(log(value) - u_mouse)` on the log scale.
- **Vectorization:** Keep formatting utilities vectorized (e.g., `dplyr::case_when()` rather than scalar `if`) so they execute safely inside `dplyr::mutate()`.
- **Plotting Standards:** Use the colorblind-safe Okabe–Ito palette (`M1`–`M6`) and display log-analyzed panels in **original units** on `scale_y_log10()` (plus `scale_x_log10()` for log-log dose-response profiles `Fig4H` and `Fig4F`).

---

## 5. Local Verification & Build Commands

Run all commands from the repository root (`Hsp90/`). Quarto reports in `NDNB25/doc/` reference `../R/`, `../data/`, and `../figures/` via relative paths.

```bash
# --- NDNB25 Pipeline ---
# 1. Re-extract tidy datasets from raw Excel workbooks
Rscript NDNB25/R/read_hsp90_data.R
Rscript NDNB25/R/read_exp3_data.R

# 2. Run mixed-effects analyses and export PDFs, PNGs, and CSVs
Rscript NDNB25/R/run_exp1_analysis.R
Rscript NDNB25/R/run_exp2_analysis.R
Rscript NDNB25/R/run_exp3_analysis.R

# 3. Render self-contained HTML and xelatex PDF reports
for q in exp1_analysis exp2_analysis exp3_analysis; do
  quarto render "NDNB25/doc/${q}.qmd" --to html
  quarto render "NDNB25/doc/${q}.qmd" --to pdf
done

# --- GTT Pipeline ---
Rscript GTT/R/create_master.R
Rscript GTT/R/Hsp90_GTT.R
```

### Dependencies

- **R** (≥ 4.2) packages: `tidyverse`, `readxl`, `nlme`, `mgcv`, `ggbeeswarm`, `patchwork`, `scales`, `knitr`
- **Document tooling:** `quarto` (≥ 1.6), `pandoc`, and `xelatex` (TeX Live / TinyTeX)
