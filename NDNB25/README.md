# NDNB25 Islet Ca²⁺ and cAMP Statistical Analysis (Figure 4)

This folder contains the reproducible R analysis workflow and statistical methodology for mouse pancreatic islet **Ca²⁺** and **cAMP / PKA** imaging experiments comparing **NDNB25** against vehicle control (**DMSO**) across **Figure 4** panels (`B`, `C`, `E`, `F`, `H`, `J`, and `L`).

> **Data Privacy Note:** This public repository contains **code and methodology only** (`R/`, `chats/`). Raw Excel spreadsheets, tidy datasets (`data/`), empirical results and rendered reports (`doc/`), and generated figures (`figures/` where excluded) are kept private locally and not committed to GitHub.

---

## 1. Overview of Experiments

In all experiments, pancreatic islets are isolated from individual mice and randomly assigned independently to `DMSO` (vehicle) or `NDNB25`. Because treatment is assigned to individual islets within each mouse, **islet is the experimental unit of replication** and **mouse is a random blocking factor** (an unbalanced Generalized Randomized Complete Block Design, GRCBD).

| Experiment | Figure 4 Panels | Assay & Biosensor | Design | Within-Islet Conditions | Analysis Scale |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Experiment 1** | `Fig4B`, `Fig4C`, `Fig4E` | Ca²⁺ duty cycle, Ca²⁺ oscillation period, cAMP 8G (`EPAC`) | Single-measurement GRCBD | None (one measurement per islet) | Original (`Fig4B`, `Fig4E`); `log` (`Fig4C`) |
| **Experiment 2** | `Fig4H`, `Fig4J`, `Fig4L` | IBMX dose-response (`EPAC`), PDE inhibitors (`EPAC`, `Lyn-AKAR4`) | Repeated-measures GRCBD | 5 IBMX doses (`3`–`300` µM) or 5 PDE inhibitors (`MP10`, `ITI`, `Rol`, `Cil`, `IBMX`) | `log` |
| **Experiment 3** | `Fig4F` | Glucose dose-response (`EPAC`) | Repeated-measures GRCBD | 3 glucose doses (`2.8`, `8`, `16.7` mM) | `log` |

---

## 2. Plain-Language Guide to the Statistical Methods

1. **Accounting for Mouse-to-Mouse Variation (Linear Mixed-Effects Models):**
   Islets from the same mouse share a common biological and experimental baseline (for example, mouse-to-mouse baseline shifts in biosensor ratios). We fit linear mixed-effects models by restricted maximum likelihood (REML; Harville, 1977) using `nlme::lme()`, treating `treatment` (and `condition` where applicable) as **fixed effects** and `mouse` as a **random block effect**, with `islet` nested within `mouse`. Where variability differs across treatments or conditions, variance weights (`varIdent`) are included based on likelihood-ratio tests.

2. **Log Transformation and Original-Unit Display:**
   Positive concentration/ratio and skewed period measurements (`Fig4C`, `Fig4F`, `Fig4H`, `Fig4J`, `Fig4L`) are analyzed on the natural log scale (`log(value)`) to stabilize variance and handle right-skewness. All estimated treatment effects are back-transformed to **geometric means and fold-change ratios (`NDNB25 / DMSO`)** and plotted on log-scaled axes **labeled in original units** (log-log for dose-response curves `Fig4H` and `Fig4F`; semi-log for `Fig4C`, `Fig4J`, and `Fig4L`).

3. **Repeated Measures & Multiple-Testing Control (`exp2` and `exp3`):**
   - **Step 1 (Overall test):** We first test the overall `treatment × condition` model with repeated conditions nested within islet (allowing condition-specific variance and within-islet serial correlation `corAR1` when supported). A significant pure `treatment × condition` interaction confirms that the effect of `NDNB25` depends on the dose or inhibitor.
   - **Step 2 (Per-condition comparisons):** We then compare `NDNB25` vs. `DMSO` separately at each dose or inhibitor using the Experiment 1 GRCBD model and adjust the $p$-values across conditions within each panel using **Benjamini–Hochberg (1995)** to control the False Discovery Rate (the expected proportion of false positives among conditions declared significant).
   - **Step 3 (Dose-response slope & curvature):** For `Fig4H` (IBMX) and `Fig4F` (glucose), we also analyze each islet's response slope over `log10(dose)` and test for curvature (`I(log10_dose^2)`).

4. **Removing Mouse Baseline Variation for Plotting (BLUPs):**
   Because individual mice differ in baseline level, raw pooled islet plots can obscure consistent within-mouse treatment effects. For Figure 4 plots, we subtract each mouse's estimated random intercept—its **Best Linear Unbiased Prediction (BLUP)** from the fitted mixed model—and back-transform from the log scale where applicable. Unlike subtracting a raw pooled mouse average, BLUP adjustment properly accounts for unequal numbers of `DMSO` and `NDNB25` islets per mouse while preserving each mouse's identity (color-coded with a colorblind-safe Okabe–Ito palette) and within-mouse islet spread.

---

## 3. Repository Structure

| Path | Tracked in Git? | Contents |
| :--- | :---: | :--- |
| `chats/analysis.md` | Yes | Unified statistical framework, abstracted prompts, and manuscript Methods summary |
| `chats/analysis1.md`, `analysis2.md`, `analysis3.md` | Yes | Detailed per-experiment design and modeling notes |
| `chats/data_design.md`, `chats/read_data.md` | Yes | Experimental layout, data dictionary, and Excel decoding rules |
| `R/read_hsp90_data.R`, `R/read_exp3_data.R` | Yes | Reproducible Excel-to-tidy-data (`RDS`/`CSV`) extractors |
| `R/exp{1,2,3}_helpers.R` | Yes | Modular modeling, BLUP-adjustment, CSV export, and SuperPlot functions |
| `R/run_exp{1,2,3}_analysis.R` | Yes | Standalone runners that fit all models and export plots and CSVs |
| `data/` | No (local) | Raw Excel workbooks, tidy `exp{1,2,3}.{rds,csv}`, and BLUP plot CSVs |
| `doc/` | No (local) | Quarto reports (`exp{1,2,3}_analysis.{qmd,html,pdf}`) and empirical results (`analysis{1,2,3}.md`) |
| `figures/` | Local outputs | Standalone vector BLUP PDFs (`*_blup.pdf`) and comparison/diagnostic PNGs |

---

## 4. Reproducing the Analyses Locally

### Requirements

- **R** (≥ 4.2) with packages: `tidyverse`, `readxl`, `nlme`, `mgcv`, `ggbeeswarm`, `patchwork`, `scales`, `knitr`
- **Quarto** (≥ 1.6) and a LaTeX engine (`xelatex` / TeX Live) for rendering HTML and PDF reports

### Commands (Run from Repository Root)

```bash
# 1. Extract tidy datasets from raw Excel workbooks in NDNB25/data/
Rscript NDNB25/R/read_hsp90_data.R
Rscript NDNB25/R/read_exp3_data.R

# 2. Run mixed-effects models and export BLUP PDFs, PNGs, and plot CSVs
Rscript NDNB25/R/run_exp1_analysis.R
Rscript NDNB25/R/run_exp2_analysis.R
Rscript NDNB25/R/run_exp3_analysis.R

# 3. Render HTML and PDF analysis reports (requires NDNB25/doc/exp*_analysis.qmd)
quarto render NDNB25/doc/exp1_analysis.qmd
quarto render NDNB25/doc/exp2_analysis.qmd
quarto render NDNB25/doc/exp3_analysis.qmd
```

---

## 5. Statistical References

- **Benjamini, Y., & Hochberg, Y. (1995).** Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society: Series B (Methodological)*, 57(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
- **Harville, D. A. (1977).** Maximum likelihood approaches to variance component estimation and to related problems. *Journal of the American Statistical Association*, 72(358), 320–338.
