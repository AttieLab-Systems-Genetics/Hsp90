# Analysis for Experiment 2

**Prompt:**

Design for experiment 2 follows that of experiment 1 (see `analysis1.md` in `chats/` and `doc`)
except that there are repeated measures, or conditions, applied to each islet.
That is, these are repeated measures on islets blocked within mouse.
Measurements are concentrations, which should be compared on a log scale with log transformation.
For repeated measures, analysis should involve multiple steps:

- Overall analysis with condition nested within islet, and islet nested within mouse.
- Separate analysis of treatment effect for each condition (as in experiment 1).
- For `cAMP` (`Fig4H`), analysis of slope over dose as response.

Task:

- Use data in `data/exp2.rds` to perform analysis.
- Report out as `doc/expt2_analysis.qmd` with PDF and HTML versions.
- Create figures in `figures/` with data in `data/`
- Put needed R code in `R/`

---

## Plan

### 1. Experimental Design

Each panel in Experiment 2 (`Fig4H`: IBMX dose-response on `EPAC`, `Fig4J`: PDE inhibitors on `EPAC`, `Fig4L`: PDE inhibitors on `Lyn-AKAR4`) is an **unbalanced Split-Plot / Repeated-Measures Generalized Randomized Complete Block Design (GRCBD)**, as described in [data_design.md](data_design.md):

- **Whole-plot blocking factor:** `mouse_uid` (random block; $m = 3$ mice per panel, panel-scoped because cross-panel mouse/islet sharing is unconfirmed).
- **Whole-plot experimental unit:** `islet_id` nested within `mouse_uid`, randomly assigned to `treatment` (`DMSO` vs. `NDNB25`). Islet counts per panel (`DMSO` / `NDNB25`): `Fig4H` 91 / 96, `Fig4J` 102 / 105, `Fig4L` 99 / 103.
- **Sub-plot (repeated-measures) factor:** `condition` (5 sequential conditions applied to each islet):
  - `Fig4H`: `3`, `10`, `30`, `100`, `300` µM IBMX (`dose_uM`, half-log₁₀ spaced).
  - `Fig4J` & `Fig4L`: `MP10`, `ITI` (IT1214), `Rol`, `Cil`, `IBMX`.
- **Missingness note:** In `Fig4J` `M3` Block 1, `IBMX` is missing for 25 islets (8 `DMSO`, 17 `NDNB25`); mixed-effects models (`nlme::lme`) handle this unbalanced structure naturally without discarding those islets from the other 4 inhibitors.
- **Scale:** All measurements are strictly positive concentrations/ratios (`0.94`–`1.41`). All models use `log(value)`, with estimates back-transformed to **geometric means and geometric mean ratios (`NDNB25 / DMSO`)** and plotted on a **log-scaled y-axis labeled in original units**.

### 2. Three-Step Statistical Modeling Workflow (`nlme::lme` via REML)

Each panel (`Fig4H`, `Fig4J`, `Fig4L`) is analyzed independently in R (`tidyverse`, `nlme`) via `../R/exp2_helpers.R`:

1. **Step 1 — Overall Repeated-Measures Mixed-Effects Model (per panel):**
   - Fixed effects: `log(value) ~ treatment * condition`, reporting Type III marginal $F$-values and $p$-values (`stats::anova(..., type = "marginal")`) for `treatment`, `condition`, and the **pure `treatment:condition` interaction** (verified identical to sequential Type I for the highest-order interaction term).
   - Random effects (nested hierarchy): `random = ~ 1 | mouse_uid / islet_id` (repeated conditions nested within `islet_id`, `islet_id` nested within `mouse_uid`).
   - **Variance & within-islet correlation selection (REML LRT / AIC):** Because empirical variance increases markedly across conditions (e.g., `Fig4H` SD rises from `0.028` at `3` µM to `0.070` at `300` µM; `Fig4J` SD rises from `0.012` at `MP10` to `0.094` at `IBMX`), compare:
     - Homoscedastic compound symmetry (`random = ~ 1 | mouse_uid / islet_id`),
     - Condition-heteroscedastic (`+ weights = nlme::varIdent(form = ~ 1 | condition)` or `~ 1 | condition * treatment`),
     - Serial within-islet autocorrelation (`+ correlation = nlme::corAR1(form = ~ as.integer(condition) | mouse_uid / islet_id)` or `corCAR1` on `log10(dose_uM)` for `Fig4H`).
   - **Sensitivity checks:** Excel vertical `block` nesting (`~ 1 | mouse_uid / block / islet_id`) and `mouse × treatment` heterogeneity.

2. **Step 2 — Separate Per-Condition Treatment Analysis (as in Experiment 1):**
   - For each of the 15 `(figure_panel, condition)` slices (5 doses in `Fig4H`, 5 inhibitors in `Fig4J`, 5 inhibitors in `Fig4L`), fit the Experiment 1 GRCBD model on `log(value)`:
     - Primary: `log(value) ~ treatment`, `random = ~ 1 | mouse_uid` (adding `weights = nlme::varIdent(form = ~ 1 | treatment)` when REML LRT $p < 0.05$).
     - Report back-transformed `DMSO` and `NDNB25` geometric means, `NDNB25 / DMSO` geometric mean ratio with 95% CI, df, $t$, raw $p$, Benjamini–Hochberg adjusted $p$ (across the 5 conditions per panel), mouse `ICC`, and `mouse × treatment` interaction sensitivity check (`df = 2`).
   - This directly evaluates Mark Keller's per-condition normalization proposal (`emails.md`) by comparing per-condition **LMM BLUP-adjusted** values (`exp(log(y) - u_mouse)`) against unweighted mouse-centering and Mark's pooled per-condition centering.

3. **Step 3 — `Fig4H` (`IBMX_dose`, EPAC cAMP) Dose-Response Slope Analysis:**
   - Use `log10(dose_uM)` as the dose predictor (`3, 10, 30, 100, 300` µM are evenly spaced half-log₁₀ steps, so slope = change in `log(cAMP)` per 10-fold increase in IBMX, back-transformable to fold-change per 10-fold IBMX).
   - **Two-stage islet-slope GRCBD (primary slope-as-response analysis):**
     - For each islet $k$, fit OLS `log(value) ~ log10(dose_uM)` across its 5 doses to extract the islet-specific slope $b_k$ (and intercept at `30` µM plus $R^2$).
     - Analyze islet slopes $b_k$ with the Experiment 1 GRCBD LMM: `slope ~ treatment`, `random = ~ 1 | mouse_uid` (+ `varIdent` check and `mouse:treatment` sensitivity check).
   - **One-stage joint random-slope LMM (verification & curvature check):**
     - Fit `log(value) ~ treatment * log10(dose_uM)` with random mouse intercepts and random islet intercepts + slopes, plus a quadratic curvature check (`I(log10_dose^2)`) to test whether saturation at `300` µM differs by treatment.

### 3. Visualization & Data Export Plan

All concentration plots display in **original measurement units** with mice color-coded using the Okabe–Ito palette (`M1`–`M3`), matching Experiment 1 conventions: **`Fig4H` uses a log-log scale** (`log10` IBMX dose on x-axis and `log10` EPAC ratio on y-axis, both labeled in original units), while **`Fig4J` and `Fig4L` use a semi-log scale** (categorical PDE inhibitor on x-axis, `log10` ratio on y-axis labeled in original units).

- **Per-panel BLUP-adjusted profile plots (`../figures/`):**
  - `exp2_fig4h_profile.png` & standalone vector `exp2_fig4h_blup.pdf` — log-log BLUP-adjusted IBMX dose-response curves (`DMSO` vs. `NDNB25`, colored by mouse, with GRCBD geometric means ± 95% CI).
  - `exp2_fig4j_profile.png` & standalone vector `exp2_fig4j_blup.pdf` — semi-log BLUP-adjusted EPAC PDE inhibitor SuperPlot across `MP10`, `ITI`, `Rol`, `Cil`, `IBMX`.
  - `exp2_fig4l_profile.png` & standalone vector `exp2_fig4l_blup.pdf` — semi-log BLUP-adjusted Lyn-AKAR4 PDE inhibitor SuperPlot across `MP10`, `ITI`, `Rol`, `Cil`, `IBMX`.
- **Per-condition normalization comparison SuperPlots (`../figures/`):**
  - `exp2_fig4h_superplot.png` (log-log), `exp2_fig4j_superplot.png` (semi-log), `exp2_fig4l_superplot.png` (semi-log) — comparing Raw, LMM BLUP-adjusted, Unweighted mouse-centered, and Mark's pooled per-condition centering across conditions.
- **`Fig4H` dose-response slope plots (`../figures/`):**
  - `exp2_fig4h_slope_superplot.png` (Raw vs. BLUP vs. Unweighted vs. Mark's pooled) and standalone vector `exp2_fig4h_slope_blup.pdf`.
- **Diagnostics (`../figures/`):**
  - `exp2_diagnostics.png` — normalized residuals vs. fitted and Normal Q-Q plots for the 3 overall repeated-measures models.
- **Tidy CSV exports (`../data/`, gitignored):**
  - `exp2_fig4h_blup.csv`, `exp2_fig4j_blup.csv`, `exp2_fig4l_blup.csv` — islet-level raw and per-condition mouse-adjusted values (`u_mouse`, `value_raw`, `value_blup`, `value_unweighted`, `value_mark`).
  - `exp2_fig4h_slopes.csv` — islet-level fitted dose-response slopes (`log10(dose_uM)`), intercepts, $R^2$, and mouse BLUP-adjusted slopes.

### 4. Implementation & File Organization (Mirroring Experiment 1)

- **Version-controlled (`NDNB25/`):**
  - `chats/analysis2.md` — methodology and analysis plan (this file).
  - `R/exp2_helpers.R` — modular data-loading, modeling, mouse-adjustment, slope-extraction, and plotting functions.
  - `R/run_exp2_analysis.R` — standalone runner script.
- **Local / gitignored (`NDNB25/doc/`, `NDNB25/data/`, `NDNB25/figures/`):**
  - `doc/exp2_analysis.qmd` → rendered to `doc/exp2_analysis.html` and `doc/exp2_analysis.pdf` (mirroring `doc/exp1_analysis.*`).
  - `doc/analysis2.md` — condensed empirical results tables, sensitivity summaries, and figure/CSV manifest (mirroring `doc/analysis1.md`).
  - `figures/exp2_*.{png,pdf}` and `data/exp2_*.csv`.

### 5. Multiple-Testing Adjustment (Benjamini–Hochberg)

In Step 2, we test `NDNB25` vs. `DMSO` separately across **5 conditions within each panel** (5 IBMX doses in `Fig4H`; 5 PDE inhibitors in `Fig4J` and `Fig4L`). Whenever multiple statistical tests are run in the same experiment, the chance of seeing a false positive ($p < 0.05$ purely by chance) increases.

To account for this, we adjust the 5 raw $p$-values within each panel using the **Benjamini–Hochberg (BH)** procedure (`stats::p.adjust(..., method = "BH")`). In plain language:

- **What it controls:** BH controls the **False Discovery Rate (FDR)** — the expected *proportion* of false positives among the conditions called statistically significant. For example, using a BH-adjusted threshold of `0.05` means that, on average, at most 5% of the conditions flagged as significant are expected to be false alarms.
- **How it works:** The 5 raw $p$-values in a panel are ranked from smallest to largest, scaled upward according to their rank (`p_adj = min(1, p * m / rank)`, enforced to be non-decreasing), so the smallest $p$-value faces the strictest adjustment (`× 5`) while larger $p$-values are adjusted more gently.
- **Why BH rather than Bonferroni:** Classic Bonferroni correction multiplies every $p$-value by 5 to guard against *even a single* false positive anywhere in the family, which can be overly conservative when several real effects are present. BH provides a standard, well-powered balance for multi-condition biomedical experiments.

**Reference:**

- Benjamini, Y., & Hochberg, Y. (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society: Series B (Methodological)*, 57(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
