# NDNB25 Statistical Analysis Specification

This document records the **experiment-specific** design, modeling choices, and repository map for NDNB25 Figure 4 Experiments 1–3 (`chats/analysis1.md`, `chats/analysis2.md`, and `chats/analysis3.md`). For the general statistical framework, reusable AI prompt templates, REML mixed-effects blueprint, Benjamini–Hochberg explanation, and BLUP SuperPlot methodology, see
[Nested and Repeated-Measures Designs](https://byandell.github.io/DocumentTools/datasci/).

Version-controlled files in `chats/` and `R/` contain methodology and code only; empirical results, reports, and data-derived tables live in gitignored `doc/`, `data/`, and `figures/`.

---

## 1. NDNB25 Figure 4 Experiment Matrix

Across all seven Figure 4 panels, pancreatic islets are isolated from each mouse and randomly assigned independently to `DMSO` (vehicle control) or `NDNB25` (`mouse_uid` = random block, panel-scoped; `islet_id` = experimental unit of replication nested within `mouse_uid`). **`exp1`** is a simpler single-measurement GRCBD, whereas **`exp2`** and **`exp3`** are Split-Plot / Repeated-Measures GRCBDs with sequential conditions applied to each islet (see [nested.md §1](nested.md#1-experimental-design-primer)):

| Experiment | Panels | Assay / Biosensor | Design Type | Repeated Factor (Within Islet) | Modeling Scale | Plot Display Scale |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`exp1`** | `Fig4B`, `Fig4C`, `Fig4E` | Ca²⁺ duty cycle, Ca²⁺ period, cAMP 8G (`EPAC`) | **Simple GRCBD** | None (single measurement per islet) | Original (`Fig4B`, `Fig4E`); `log(value)` (`Fig4C`) | Linear (`Fig4B`, `Fig4E`); semi-log in original units (`Fig4C`) |
| **`exp2`** | `Fig4H`, `Fig4J`, `Fig4L` | IBMX dose (`EPAC`), PDE inhibitors (`EPAC`, `Lyn-AKAR4`) | **Repeated-Measures GRCBD** | 5 doses (`3`, `10`, `30`, `100`, `300` µM IBMX) or 5 PDE inhibitors (`MP10`, `ITI`, `Rol`, `Cil`, `IBMX`) | `log(value)` | Log-log (`Fig4H`); semi-log (`Fig4J`, `Fig4L`), original units |
| **`exp3`** | `Fig4F` | Glucose dose-response (`EPAC`) | **Repeated-Measures GRCBD** | 3 glucose doses (`2.8`, `8`, `16.7` mM) | `log(value)` | Log-log (`Fig4F` profile) & semi-log (by dose), original units |

---

## 2. NDNB25-Specific Modeling & Plotting Choices

Applying the general workflow in [nested.md §2–§3](nested.md#2-core-modeling-approaches--blueprint) and [§6](nested.md#6-reusable-ai-prompt-templates) to the NDNB25 datasets:

- **Input datasets:** `../data/exp1.rds`, `../data/exp2.rds` (from `../R/read_hsp90_data.R`), and `../data/exp3.rds` (from `../R/read_exp3_data.R` reading cols `A–J` of the revised `Fig4F` workbook).
- **Panel-specific extensions:**
  - `Fig4B` (`Ca_duty_cycle`): Includes a two-part hurdle decomposition separating non-oscillating islets (`value == 0`) from duty cycle among oscillating islets (`value > 0`).
  - `Fig4C` (`Ca_oscillation_period`): Modeled on `log(value)` with a raw-scale heteroscedastic sensitivity check; displayed on a `log10` y-axis in original units.
  - `Fig4H` (`IBMX_dose`) & `Fig4F` (`cAMP_glucose_dose`): Include Step 3 dose-response slope (`log10(dose)`), quadratic curvature (`I(log10_dose_c^2)`), and (`Fig4F`) segment-contrast (`8 vs 2.8` mM, `16.7 vs 8` mM) analyses.
  - `Fig4J` (`PDE_inhibitors`, `EPAC`): REML mixed models naturally accommodate the missing `IBMX` block in `M3` Block 1 without dropping those islets from the other four inhibitors.
- **Excel vertical `block` sensitivity:** All three experiments include a sensitivity check nesting Excel blank-row `block` within `mouse_uid`.
- **Normalization comparison:** Four-way comparison SuperPlots include Mark Keller's pooled mouse-mean subtraction (`emails.md`) alongside Raw, LMM BLUP-adjusted, and Unweighted mouse-centered views.

---

## 3. Manuscript Methods Summary

Adapted from `../doc/supplement/Design.md` (generalized to cover all seven Figure 4 panels across Experiments 1–3; see [nested.md §4](nested.md#4-generic-manuscript-methods-template) for the generic template):

> Data were analyzed using linear mixed-effects models fit by restricted maximum likelihood (REML; Harville, 1977), with `treatment` (`DMSO` vs. `NDNB25`) and—for repeated-measures panels—`condition` as fixed effects, `mouse` as a random block effect, `islet` as the experimental unit of replication nested within mouse, and treatment- or condition-specific residual variance where supported by likelihood-ratio tests. All measurements except `Fig4B` and `Fig4E` were log-transformed prior to analysis. For the simpler single-measurement panels (`exp1`: `Fig4B`, `Fig4C`, `Fig4E`), treatment was tested directly within mouse. For the repeated-measures panels (`exp2`: `Fig4H`, `Fig4J`, `Fig4L` with five conditions per islet; `exp3`: `Fig4F` with three glucose conditions per islet), data were first analyzed with an overall repeated-measures mixed-effects model (`treatment × condition`, with islets nested within mouse). Because there were highly significant pure `treatment × condition` interactions, treatment was then compared separately within each condition using a mixed model with mouse as a random intercept, and *p*-values were adjusted across conditions within each panel by Benjamini–Hochberg (1995). Plotted islet values in **Fig4** panels are best linear unbiased predictions (BLUPs) with the estimated mouse effect removed and, for log-transformed panels, back-transformed to original units.

---

## 4. NDNB25 Repository Map

| Component | Experiment 1 | Experiment 2 | Experiment 3 |
| :--- | :--- | :--- | :--- |
| **Detailed Notes (`chats/`)** | [analysis1.md](analysis1.md) | [analysis2.md](analysis2.md) | [analysis3.md](analysis3.md) |
| **R Code (`../R/`)** | `read_hsp90_data.R`, `exp1_helpers.R`, `run_exp1_analysis.R` | `read_hsp90_data.R`, `exp2_helpers.R`, `run_exp2_analysis.R` | `read_exp3_data.R`, `exp3_helpers.R`, `run_exp3_analysis.R` |
| **Results & Reports (gitignored `../doc/`)** | `analysis1.md`, `exp1_analysis.{qmd,html,pdf}` | `analysis2.md`, `exp2_analysis.{qmd,html,pdf}` | `analysis3.md`, `exp3_analysis.{qmd,html,pdf}` |
| **BLUP PDFs (`../figures/`)** | `exp1_fig4{b,c,e}_blup.pdf` | `exp2_fig4{h,j,l}_blup.pdf`, `exp2_fig4h_slope_blup.pdf` | `exp3_fig4f_blup.pdf`, `exp3_fig4f_by_dose_blup.pdf`, `exp3_fig4f_slope_blup.pdf` |
| **Data & BLUP CSVs (gitignored `../data/`)** | `exp1.{rds,csv}`, `exp1_fig4{b,c,e}_blup.csv` | `exp2.{rds,csv}`, `exp2_fig4{h,j,l}_blup.csv`, `exp2_fig4h_slopes.csv` | `exp3.{rds,csv}`, `exp3_fig4f_blup.csv`, `exp3_fig4f_slopes.csv` |
