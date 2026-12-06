# NDNB25 Statistical Analysis Framework

This document abstracts the experimental designs, prompts, and mixed-effects analysis plan across Experiments 1–3 (`chats/analysis1.md`, `chats/analysis2.md`, and `chats/analysis3.md`). Version-controlled files in `chats/` and `R/` contain methodology and code only; empirical results, reports, and data-derived tables live in gitignored `doc/`, `data/`, and `figures/`.

---

## 1. Unified Experimental Designs (`exp1` vs. `exp2` & `exp3`)

Across all three experiments, islets are isolated from each mouse and randomly assigned independently to vehicle control (`DMSO`) or treatment (`NDNB25`). Thus, in every panel:

- **Blocking factor:** `mouse_uid` (random block, panel-scoped because cross-panel mouse/islet sharing is unconfirmed).
- **Experimental unit of replication:** Individual `islet_id` nested within `mouse_uid` (**not** subsampling).

The key structural difference is whether each islet is measured **once** (`exp1`) or **repeatedly across sequential conditions** (`exp2` and `exp3`):

| Experiment | Panels | Assay / Biosensor | Design Type | Repeated Factor (Within Islet) | Modeling Scale | Plot Display Scale |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`exp1`** | `Fig4B`, `Fig4C`, `Fig4E` | Ca²⁺ duty cycle, Ca²⁺ period, cAMP 8G (`EPAC`) | **Simple GRCBD** (single measurement per islet) | None | Original (`Fig4B`, `Fig4E`); `log(value)` (`Fig4C`) | Linear (`Fig4B`, `Fig4E`); semi-log in original units (`Fig4C`) |
| **`exp2`** | `Fig4H`, `Fig4J`, `Fig4L` | IBMX dose (`EPAC`), PDE inhibitors (`EPAC`, `Lyn-AKAR4`) | **Split-Plot / Repeated-Measures GRCBD** | 5 doses (`3`–`300` µM IBMX) or 5 PDE inhibitors (`MP10`, `ITI`, `Rol`, `Cil`, `IBMX`) | `log(value)` | Log-log (`Fig4H`); semi-log (`Fig4J`, `Fig4L`), original units |
| **`exp3`** | `Fig4F` | Glucose dose-response (`EPAC`) | **Split-Plot / Repeated-Measures GRCBD** | 3 glucose doses (`2.8`, `8`, `16.7` mM) | `log(value)` | Log-log (`Fig4F` profile) & semi-log (by dose), original units |

---

## 2. Abstracted Prompts

### Prompt A — Single-Measurement GRCBD (`exp1`)

> Analyze each panel in `data/exp1.rds` as an unbalanced Generalized Randomized Complete Block Design (GRCBD) with `mouse_uid` as random block and `islet_id` as the experimental unit of replication assigned to `DMSO` vs. `NDNB25`. Model `Fig4B` and `Fig4E` on the original scale and `Fig4C` on `log(value)` (displayed on a log scale in original units). Include variance-heterogeneity (`varIdent`), `mouse × treatment`, Excel `block`, and `Fig4B` zero-inflation (hurdle) checks.

### Prompt B — Repeated-Measures / Split-Plot GRCBD (`exp2`, `exp3`)

> Analyze each panel in `data/exp2.rds` and `data/exp3.rds` as an unbalanced Repeated-Measures GRCBD on `log(value)` with sequential `condition`s nested within `islet_id` and `islet_id` nested within `mouse_uid`:
> 1. **Overall model:** Fit `log(value) ~ treatment * condition` (`random = ~ 1 | mouse_uid / islet_id`), selecting condition-specific variance (`varIdent`) and within-islet serial autocorrelation (`corAR1`) via REML LRT. Report a compact table of Type III marginal $F$-values and $p$-values for `Trt`, `Cond`, and the **pure `Trt:Cond` interaction**, with a brief explanation.
> 2. **Per-condition analysis:** Fit the single-measurement GRCBD model (`exp1` workflow) separately for each condition, applying Benjamini–Hochberg (1995) $p$-value adjustment across conditions within each panel.
> 3. **Dose-response curve analysis (`Fig4H`, `Fig4F`):** Analyze islet-level slopes over `log10(dose)` as a response via GRCBD LMM, verified by a one-stage joint random-slope LMM, quadratic curvature check (`I(log10_dose^2)`), and segment contrasts where non-monotonic (`Fig4F`).

### Prompt C — Mouse-Adjusted Visualizations, Exports & Reports (All Experiments)

> Visualize islet-level data in **original units** (log-log for dose-response profiles; semi-log for `Fig4C` and categorical inhibitor/dose panels) with individual mouse baseline variation removed via LMM BLUPs (`y - u_mouse`, or `exp(log(y) - u_mouse)` on log scale) and mice identified by color (Okabe–Ito palette). Compare Raw, LMM BLUP-adjusted, Unweighted mouse-centered, and Mark's pooled mouse-centered views. Export standalone vector PDFs of BLUP plots (`figures/`), tidy CSVs of raw and mouse-adjusted values (`data/`), Quarto HTML/PDF reports (`doc/exp{1,2,3}_analysis.{qmd,html,pdf}`), and condensed empirical results (`doc/analysis{1,2,3}.md`).

---

## 3. Unified Analysis & Visualization Plan

### A. Core GRCBD Model (`exp1`, and Step 2 of `exp2` & `exp3`)

Fit via `nlme::lme()` using restricted maximum likelihood (REML):

- **Primary model:** `y ~ treatment`, `random = ~ 1 | mouse_uid`, testing `treatment` against the islet experimental-unit error.
- **Heteroscedasticity selection:** Compare with `weights = nlme::varIdent(form = ~ 1 | treatment)` via REML LRT; retain when $p < 0.05$.
- **Sensitivity checks:**
  - `mouse × treatment` heterogeneity (`random = ~ 1 | mouse_uid / treatment`, $\text{df} = m - 1$) and paired mouse-level $t$-tests.
  - Nested Excel vertical `block` random effects (`~ 1 | mouse_uid / block_id`).
  - Panel-specific: `Fig4B` two-part hurdle model (`value == 0` non-oscillating probability via mouse-stratified CMH + binomial `mgcv::gam`; continuous `value > 0` via GRCBD LMM) and `Fig4C` raw-scale sensitivity.

### B. Repeated-Measures Extension (`exp2` & `exp3`)

1. **Step 1 — Overall RM-GRCBD:** `log(value) ~ treatment * condition` with `random = ~ 1 | mouse_uid / islet_id`. Compare homoscedastic, condition-heteroscedastic (`varIdent(~ 1 | condition)`), and serial-correlation (`corAR1`) structures via REML LRT. Report a dedicated compact table of Type III marginal $F$-values and $p$-values for `Trt`, `Cond` (or `Gluc`), and the **pure `Trt:Cond` interaction** (verified identical to Type I sequential ANOVA for the highest-order interaction).
2. **Step 2 — Per-Condition GRCBD:** Apply Model A separately to each condition within a panel, back-transforming estimates to geometric means and geometric mean ratios (`NDNB25 / DMSO`) in original units, with **Benjamini–Hochberg (BH)** FDR adjustment (`stats::p.adjust(..., method = "BH")`) across the conditions within each panel (controlling the expected proportion of false positives among declared significant conditions).
3. **Step 3 — Dose-Response Slope & Curvature (`Fig4H`, `Fig4F`):** Fit per-islet OLS `log(value) ~ log10(dose)` (centered at the middle dose) and analyze islet slopes via Model A, verified with a one-stage joint random-slope LMM (`random = list(mouse_uid = ~ 1, islet_id = ~ log10_dose_c)`), quadratic curvature check (`I(log10_dose_c^2)`), and segment contrasts (`Fig4F`).

### C. Visualization & Mouse-Variation Removal

- **BLUP adjustment:** Remove each mouse's estimated random intercept $\hat{u}_i$ ($y_{ijk} - \hat{u}_i$ on original scale; $\exp(\log y_{ijk} - \hat{u}_i)$ on log scale), handling unbalanced islet counts without shifting mouse baselines toward the larger treatment arm (a bias present in pooled mouse-mean subtraction).
- **SuperPlot layers:** Semi-transparent individual islets colored by `mouse` (Okabe–Ito palette), outlined mouse means connected across treatments/doses, and black crossbars ± 95% CIs for LMM marginal estimates.
- **Note on mouse mean separation:** Subtracting a single additive baseline $\hat{u}_i$ per mouse aligns mouse midpoints without altering mouse-specific treatment slopes; when mice differ in treatment slope (`mouse × treatment` heterogeneity), individual mouse means scatter around the overall marginal mean rather than collapsing onto it.
- **Diagnostics:** Normalized residuals vs. fitted values and Normal Q-Q plots for every primary model.

---

## 4. Manuscript Methods Summary

Adapted from `../doc/supplement/Design.md` (generalized to cover all seven Figure 4 panels across Experiments 1–3):

> Data were analyzed using linear mixed-effects models fit by restricted maximum likelihood (REML; Harville, 1977), with `treatment` (`DMSO` vs. `NDNB25`) and—for repeated-measures panels—`condition` as fixed effects, `mouse` as a random block effect, `islet` as the experimental unit of replication nested within mouse, and treatment- or condition-specific residual variance where supported by likelihood-ratio tests. All measurements except `Fig4B` and `Fig4E` were log-transformed prior to analysis. For the simpler single-measurement panels (`exp1`: `Fig4B`, `Fig4C`, `Fig4E`), treatment was tested directly within mouse. For the repeated-measures panels (`exp2`: `Fig4H`, `Fig4J`, `Fig4L` with five conditions per islet; `exp3`: `Fig4F` with three glucose conditions per islet), data were first analyzed with an overall repeated-measures mixed-effects model (`treatment × condition`, with islets nested within mouse). Because there were highly significant pure `treatment × condition` interactions, treatment was then compared separately within each condition using a mixed model with mouse as a random intercept, and *p*-values were adjusted across conditions within each panel by Benjamini–Hochberg (1995). Plotted islet values in **Fig4** panels are best linear unbiased predictions (BLUPs) with the estimated mouse effect removed and, for log-transformed panels, back-transformed to original units.

---

## 5. References & Repository Map

- **Multiple-testing adjustment:** Benjamini, Y., & Hochberg, Y. (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society: Series B (Methodological)*, 57(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
- **REML estimation:** Harville, D. A. (1977). Maximum likelihood approaches to variance component estimation and to related problems. *Journal of the American Statistical Association*, 72(358), 320–338.

| Component | Experiment 1 | Experiment 2 | Experiment 3 |
| :--- | :--- | :--- | :--- |
| **Detailed Methodology (`chats/`)** | [analysis1.md](analysis1.md) | [analysis2.md](analysis2.md) | [analysis3.md](analysis3.md) |
| **R Code (`../R/`)** | `read_hsp90_data.R`, `exp1_helpers.R`, `run_exp1_analysis.R` | `read_hsp90_data.R`, `exp2_helpers.R`, `run_exp2_analysis.R` | `read_exp3_data.R`, `exp3_helpers.R`, `run_exp3_analysis.R` |
| **Results & Reports (gitignored `../doc/`)** | `analysis1.md`, `exp1_analysis.{qmd,html,pdf}` | `analysis2.md`, `exp2_analysis.{qmd,html,pdf}` | `analysis3.md`, `exp3_analysis.{qmd,html,pdf}` |
| **BLUP PDFs (`../figures/`)** | `exp1_fig4{b,c,e}_blup.pdf` | `exp2_fig4{h,j,l}_blup.pdf`, `exp2_fig4h_slope_blup.pdf` | `exp3_fig4f_blup.pdf`, `exp3_fig4f_by_dose_blup.pdf`, `exp3_fig4f_slope_blup.pdf` |
| **Data & BLUP CSVs (gitignored `../data/`)** | `exp1.{rds,csv}`, `exp1_fig4{b,c,e}_blup.csv` | `exp2.{rds,csv}`, `exp2_fig4{h,j,l}_blup.csv`, `exp2_fig4h_slopes.csv` | `exp3.{rds,csv}`, `exp3_fig4f_blup.csv`, `exp3_fig4f_slopes.csv` |

## 1. Unified Experimental Designs (`exp1` vs. `exp2` & `exp3`)

Across all three experiments, islets are isolated from each mouse and randomly assigned independently to vehicle control (`DMSO`) or treatment (`NDNB25`). Thus, in every panel:

- **Blocking factor:** `mouse_uid` (random block, panel-scoped because cross-panel mouse/islet sharing is unconfirmed).
- **Experimental unit of replication:** Individual `islet_id` nested within `mouse_uid` (**not** subsampling).

The key structural difference is whether each islet is measured **once** (`exp1`) or **repeatedly across sequential conditions** (`exp2` and `exp3`):

| Experiment | Panels | Assay / Biosensor | Design Type | Repeated Factor (Within Islet) | Modeling Scale | Plot Display Scale |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`exp1`** | `Fig4B`, `Fig4C`, `Fig4E` | Ca²⁺ duty cycle, Ca²⁺ period, cAMP 8G (`EPAC`) | **Simple GRCBD** (single measurement per islet) | None | Original (`Fig4B`, `Fig4E`); `log(value)` (`Fig4C`) | Linear (`Fig4B`, `Fig4E`); semi-log in original units (`Fig4C`) |
| **`exp2`** | `Fig4H`, `Fig4J`, `Fig4L` | IBMX dose (`EPAC`), PDE inhibitors (`EPAC`, `Lyn-AKAR4`) | **Split-Plot / Repeated-Measures GRCBD** | 5 doses (`3`–`300` µM IBMX) or 5 PDE inhibitors (`MP10`, `ITI`, `Rol`, `Cil`, `IBMX`) | `log(value)` | Log-log (`Fig4H`); semi-log (`Fig4J`, `Fig4L`), original units |
| **`exp3`** | `Fig4F` | Glucose dose-response (`EPAC`) | **Split-Plot / Repeated-Measures GRCBD** | 3 glucose doses (`2.8`, `8`, `16.7` mM) | `log(value)` | Log-log (`Fig4F` profile) & semi-log (by dose), original units |

---

## 2. Abstracted Prompts

### Prompt A — Single-Measurement GRCBD (`exp1`)

> Analyze each panel in `data/exp1.rds` as an unbalanced Generalized Randomized Complete Block Design (GRCBD) with `mouse_uid` as random block and `islet_id` as the experimental unit of replication assigned to `DMSO` vs. `NDNB25`. Model `Fig4B` and `Fig4E` on the original scale and `Fig4C` on `log(value)` (displayed on a log scale in original units). Include variance-heterogeneity (`varIdent`), `mouse × treatment`, Excel `block`, and `Fig4B` zero-inflation (hurdle) checks.

### Prompt B — Repeated-Measures / Split-Plot GRCBD (`exp2`, `exp3`)

> Analyze each panel in `data/exp2.rds` and `data/exp3.rds` as an unbalanced Repeated-Measures GRCBD on `log(value)` with sequential `condition`s nested within `islet_id` and `islet_id` nested within `mouse_uid`:
> 1. **Overall model:** Fit `log(value) ~ treatment * condition` (`random = ~ 1 | mouse_uid / islet_id`), selecting condition-specific variance (`varIdent`) and within-islet serial autocorrelation (`corAR1`) via REML LRT. Report a compact table of Type III marginal $F$-values and $p$-values for `Trt`, `Cond`, and the **pure `Trt:Cond` interaction**, with a brief explanation.
> 2. **Per-condition analysis:** Fit the single-measurement GRCBD model (`exp1` workflow) separately for each condition, applying Benjamini–Hochberg (1995) $p$-value adjustment across conditions within each panel.
> 3. **Dose-response curve analysis (`Fig4H`, `Fig4F`):** Analyze islet-level slopes over `log10(dose)` as a response via GRCBD LMM, verified by a one-stage joint random-slope LMM, quadratic curvature check (`I(log10_dose^2)`), and segment contrasts where non-monotonic (`Fig4F`).

### Prompt C — Mouse-Adjusted Visualizations, Exports & Reports (All Experiments)

> Visualize islet-level data in **original units** (log-log for dose-response profiles; semi-log for `Fig4C` and categorical inhibitor/dose panels) with individual mouse baseline variation removed via LMM BLUPs (`y - u_mouse`, or `exp(log(y) - u_mouse)` on log scale) and mice identified by color (Okabe–Ito palette). Compare Raw, LMM BLUP-adjusted, Unweighted mouse-centered, and Mark's pooled mouse-centered views. Export standalone vector PDFs of BLUP plots (`figures/`), tidy CSVs of raw and mouse-adjusted values (`data/`), Quarto HTML/PDF reports (`doc/exp{1,2,3}_analysis.{qmd,html,pdf}`), and condensed empirical results (`doc/analysis{1,2,3}.md`).

---

## 3. Unified Analysis & Visualization Plan

### A. Core GRCBD Model (`exp1`, and Step 2 of `exp2` & `exp3`)

Fit via `nlme::lme()` using restricted maximum likelihood (REML):

- **Primary model:** `y ~ treatment`, `random = ~ 1 | mouse_uid`, testing `treatment` against the islet experimental-unit error.
- **Heteroscedasticity selection:** Compare with `weights = nlme::varIdent(form = ~ 1 | treatment)` via REML LRT; retain when $p < 0.05$.
- **Sensitivity checks:**
  - `mouse × treatment` heterogeneity (`random = ~ 1 | mouse_uid / treatment`, $\text{df} = m - 1$) and paired mouse-level $t$-tests.
  - Nested Excel vertical `block` random effects (`~ 1 | mouse_uid / block_id`).
  - Panel-specific: `Fig4B` two-part hurdle model (`value == 0` non-oscillating probability via mouse-stratified CMH + binomial `mgcv::gam`; continuous `value > 0` via GRCBD LMM) and `Fig4C` raw-scale sensitivity.

### B. Repeated-Measures Extension (`exp2` & `exp3`)

1. **Step 1 — Overall RM-GRCBD:** `log(value) ~ treatment * condition` with `random = ~ 1 | mouse_uid / islet_id`. Compare homoscedastic, condition-heteroscedastic (`varIdent(~ 1 | condition)`), and serial-correlation (`corAR1`) structures via REML LRT. Report a dedicated compact table of Type III marginal $F$-values and $p$-values for `Trt`, `Cond` (or `Gluc`), and the **pure `Trt:Cond` interaction** (verified identical to Type I sequential ANOVA for the highest-order interaction).
2. **Step 2 — Per-Condition GRCBD:** Apply Model A separately to each condition within a panel, back-transforming estimates to geometric means and geometric mean ratios (`NDNB25 / DMSO`) in original units, with **Benjamini–Hochberg (BH)** FDR adjustment (`stats::p.adjust(..., method = "BH")`) across the conditions within each panel (controlling the expected proportion of false positives among declared significant conditions).
3. **Step 3 — Dose-Response Slope & Curvature (`Fig4H`, `Fig4F`):** Fit per-islet OLS `log(value) ~ log10(dose)` (centered at the middle dose) and analyze islet slopes via Model A, verified with a one-stage joint random-slope LMM (`random = list(mouse_uid = ~ 1, islet_id = ~ log10_dose_c)`), quadratic curvature check (`I(log10_dose_c^2)`), and segment contrasts (`Fig4F`).

### C. Visualization & Mouse-Variation Removal

- **BLUP adjustment:** Remove each mouse's estimated random intercept $\hat{u}_i$ ($y_{ijk} - \hat{u}_i$ on original scale; $\exp(\log y_{ijk} - \hat{u}_i)$ on log scale), handling unbalanced islet counts without shifting mouse baselines toward the larger treatment arm (a bias present in pooled mouse-mean subtraction).
- **SuperPlot layers:** Semi-transparent individual islets colored by `mouse` (Okabe–Ito palette), outlined mouse means connected across treatments/doses, and black crossbars ± 95% CIs for LMM marginal estimates.
- **Note on mouse mean separation:** Subtracting a single additive baseline $\hat{u}_i$ per mouse aligns mouse midpoints without altering mouse-specific treatment slopes; when mice differ in treatment slope (`mouse × treatment` heterogeneity), individual mouse means scatter around the overall marginal mean rather than collapsing onto it.
- **Diagnostics:** Normalized residuals vs. fitted values and Normal Q-Q plots for every primary model.

---

## 4. Manuscript Methods Summary

Adapted from `../doc/supplement/Design.md` (generalized to cover all seven Figure 4 panels across Experiments 1–3):

> Data were analyzed using linear mixed-effects models fit by restricted maximum likelihood (REML; Harville, 1977), with `treatment` (`DMSO` vs. `NDNB25`) and—for repeated-measures panels—`condition` as fixed effects, `mouse` as a random block effect, `islet` as the experimental unit of replication nested within mouse, and treatment- or condition-specific residual variance where supported by likelihood-ratio tests. All measurements except `Fig4B` and `Fig4E` were log-transformed prior to analysis. For the simpler single-measurement panels (`exp1`: `Fig4B`, `Fig4C`, `Fig4E`), treatment was tested directly within mouse. For the repeated-measures panels (`exp2`: `Fig4H`, `Fig4J`, `Fig4L` with five conditions per islet; `exp3`: `Fig4F` with three glucose conditions per islet), data were first analyzed with an overall repeated-measures mixed-effects model (`treatment × condition`, with islets nested within mouse). Because there were highly significant pure `treatment × condition` interactions, treatment was then compared separately within each condition using a mixed model with mouse as a random intercept, and *p*-values were adjusted across conditions within each panel by Benjamini–Hochberg (1995). Plotted islet values in **Fig4** panels are best linear unbiased predictions (BLUPs) with the estimated mouse effect removed and, for log-transformed panels, back-transformed to original units.

---

## 5. References & Repository Map

- **Multiple-testing adjustment:** Benjamini, Y., & Hochberg, Y. (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society: Series B (Methodological)*, 57(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
- **REML estimation:** Harville, D. A. (1977). Maximum likelihood approaches to variance component estimation and to related problems. *Journal of the American Statistical Association*, 72(358), 320–338.

| Component | Experiment 1 | Experiment 2 | Experiment 3 |
| :--- | :--- | :--- | :--- |
| **Detailed Methodology (`chats/`)** | [analysis1.md](analysis1.md) | [analysis2.md](analysis2.md) | [analysis3.md](analysis3.md) |
| **R Code (`../R/`)** | `read_hsp90_data.R`, `exp1_helpers.R`, `run_exp1_analysis.R` | `read_hsp90_data.R`, `exp2_helpers.R`, `run_exp2_analysis.R` | `read_exp3_data.R`, `exp3_helpers.R`, `run_exp3_analysis.R` |
| **Results & Reports (gitignored `../doc/`)** | `analysis1.md`, `exp1_analysis.{qmd,html,pdf}` | `analysis2.md`, `exp2_analysis.{qmd,html,pdf}` | `analysis3.md`, `exp3_analysis.{qmd,html,pdf}` |
| **BLUP PDFs (`../figures/`)** | `exp1_fig4{b,c,e}_blup.pdf` | `exp2_fig4{h,j,l}_blup.pdf`, `exp2_fig4h_slope_blup.pdf` | `exp3_fig4f_blup.pdf`, `exp3_fig4f_by_dose_blup.pdf`, `exp3_fig4f_slope_blup.pdf` |
| **Data & BLUP CSVs (gitignored `../data/`)** | `exp1.{rds,csv}`, `exp1_fig4{b,c,e}_blup.csv` | `exp2.{rds,csv}`, `exp2_fig4{h,j,l}_blup.csv`, `exp2_fig4h_slopes.csv` | `exp3.{rds,csv}`, `exp3_fig4f_blup.csv`, `exp3_fig4f_slopes.csv` |
