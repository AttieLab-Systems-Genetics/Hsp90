# NDNB25 Analysis

## Experiment 1

### Experimental Design

Each Experiment 1 panel (`Fig4B`: Ca²⁺ duty cycle, `Fig4C`: Ca²⁺ oscillation period, `Fig4E`: cAMP 8G EPAC sensor) follows an **unbalanced Generalized Randomized Complete Block Design (GRCBD)**, as described in [data_design.md](data_design.md):

- **Blocking factor:** `mouse_uid` (random block effect; panel-scoped because cross-panel mouse/islet identity is unconfirmed).
- **Experimental unit of replication:** Individual `islet_id` within `mouse_uid`. Treatment (`DMSO` control vs. `NDNB25`) was randomly assigned independently to islets within each mouse; thus **islet is the experimental unit of replication (not subsampling)**, providing genuine within-cell replication for estimating residual error and testing mouse-by-treatment heterogeneity.
- **Input data:** `../data/exp1.rds`.

### Statistical Modeling Workflow

Each panel (`Fig4B`, `Fig4C`, `Fig4E`) is analyzed independently in R (`tidyverse`, `nlme`, `mgcv`) via `../R/exp1_helpers.R`:

1. **Primary GRCBD Mixed-Effects Model (`nlme::lme` via REML):**
   - Additive random-block model: `y ~ treatment`, `random = ~ 1 | mouse_uid`, testing the fixed treatment effect against the islet experimental-unit error.
   - Heteroscedasticity check: compare with `weights = nlme::varIdent(form = ~ 1 | treatment)` via REML likelihood-ratio test (LRT) and retain treatment-specific residual variance when significant ($p < 0.05$).
   - **Modeling scale:** `Fig4B` and `Fig4E` on the original scale; `Fig4C` (`Ca_oscillation_period`) on `log(value)` to address right-skewness and heteroscedasticity, with estimates back-transformed to original units (geometric means and fold-change ratio) and displayed on a log-scaled axis labeled in original units.

2. **Mouse × Treatment Heterogeneity & Sensitivity Checks:**
   - Because each `(mouse, treatment)` cell has replicated islets, fit `random = ~ 1 | mouse_uid / treatment` to test treatment-effect heterogeneity across mice (REML LRT) and report the random-interaction $p$-value ($\text{df} = m - 1$) alongside mouse-level paired $t$-tests as a population-of-mice generalizability check.
   - **`Fig4B` two-part hurdle decomposition:** Separate binary oscillation status (`value > 0` vs. `value == 0`; mouse-stratified Cochran–Mantel–Haenszel test and binomial `mgcv::gam` with random mouse intercept) from continuous duty cycle among oscillating islets (`value > 0`, GRCBD LMM).
   - **`Fig4C` raw-scale sensitivity:** Compare primary log-scale GRCBD model against a raw-scale heteroscedastic GRCBD LMM.
   - **Excel `block` sensitivity:** Check whether adding nested vertical row blocks (`~ 1 | mouse_uid / block_id`) alters conclusions.

3. **Diagnostics:**
   - Normalized residuals vs. fitted values and Normal Q-Q plots, variance components, and mouse intraclass correlation (`ICC(mouse)`).

### Visualization: Removing Mouse Variation (Color-Coded by Mouse)

To visualize treatment effects with individual mouse baseline variation removed while keeping mouse identity visible, each panel is displayed as a four-way side-by-side **SuperPlot** (`ggplot2` + `ggbeeswarm`) in **original measurement units** (for `Fig4C`, on a `log10` y-axis with original-unit tick labels):

1. **Raw (unadjusted):** Observed islet values.
2. **LMM BLUP-adjusted:** Subtract each mouse's estimated random intercept $\hat{u}_i$ from the primary GRCBD model ($y_{ijk} - \hat{u}_i$; for `Fig4C`, $\exp(\log y_{ijk} - \hat{u}_i)$), properly accounting for unbalanced islet counts per mouse × treatment.
3. **Unweighted mouse-centered:** Subtract the unweighted average of each mouse's `DMSO` and `NDNB25` means and add back the grand unweighted mean (multiplicative on `Fig4C`).
4. **Mark's pooled mouse-centered:** $(y_{ijk} - \bar{y}_{i\cdot\cdot}) + \bar{y}_{\cdot\cdot\cdot}$ on original units, shown alongside the model-based and unweighted methods for direct comparison.

**Plot layers:** Semi-transparent individual islets colored by `mouse` (colorblind-safe Okabe-Ito palette), larger outlined mouse means connected across `DMSO` and `NDNB25` by colored lines, and black crossbars ± error bars showing LMM marginal means and 95% CIs.

**Note on mouse mean separation after adjustment:** Removing the additive mouse baseline ($u_i$) shifts both `DMSO` and `NDNB25` for a mouse by the same scalar amount, aligning mouse midpoints without altering mouse-specific treatment slopes. Consequently, when mice differ in their treatment slope (`mouse × treatment` heterogeneity), individual mouse means scatter symmetrically around the overall treatment mean rather than collapsing onto it; mild Empirical Bayes shrinkage in BLUP and unequal `DMSO`/`NDNB25` islet counts in Mark's pooled centering introduce additional minor shifts.

### Implementation & Results

- **Code:** `../R/exp1_helpers.R`, `../R/run_exp1_analysis.R`, `../exp1_analysis.qmd`
- **Standalone LMM BLUP PDFs & CSV exports:** In addition to the 4-panel comparison SuperPlots, the pipeline exports a standalone vector PDF of the **LMM BLUP-adjusted** panel (`../figures/exp1_fig4{b,c,e}_blup.pdf`) and a tidy CSV of the underlying raw and mouse-adjusted islet values (`../data/exp1_fig4{b,c,e}_blup.csv`, containing `figure_panel`, `assay`, `mouse`, `mouse_uid`, `date`, `treatment`, `block`, `islet_id`, `u_mouse`, `value_raw`, `value_blup`, `value_unweighted`, and `value_mark`).
- **Empirical results & generated outputs (local, gitignored):** See `../doc/analysis.md` (and rendered `../exp1_analysis.html`, `../exp1_analysis.pdf`, figures in `../figures/`, and CSVs in `../data/`).
