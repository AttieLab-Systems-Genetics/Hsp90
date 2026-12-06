# Analysis 3

## Prompt

This analysis concerns Figure 4F with data in
`data/cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx`.
Data have 3 mice delineated by the date in column A at the first row of its islet data.
For each row, one islet gets treatment `DMSO` (columns B-D) and
one islet gets treatment `NDNB25` (columns G-I);
missing sets (empty cells) should be ignored.
The islets are not matched; rather, islets are nested within a mouse.
There are three doses for each treatment: 2.8, 8 and 16.7.
Task:

- Read in data and create data frame exp3 similar to what was done in `chats/read_data.md`,
creating CSV and RDS files.
- Analyze similar to one of the sets in `chats/analysis1.md`:
  - Create report in `doc/exp3_analysis.{qmd,pdf}`
  - Predict data in `data/exp3_fig4f_blup.csv`
  - Plot figure `figures/exp3_fig4f_blup.pdf`.
- Document methodology in `chats/analysis3.md` and empirical results in `doc/analysis3.md`.

## Prompt for Revised Data

Revised data for analysis 3 are in
`data/sent mark-Copy of cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx`.
Ignore data after column J.
Compare with
`data/cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx`
to see if the following changes have been made properly.

- We think there are potentially two errors in this file you sent for the three mice used for the glucose vs. cAMP values.
- First, for Mouse3 (10/3/2025), Rows 107 – 120, Columns B – D, are duplicates of Rows 83 – 96, Columns B – D.
- Second, again for Mouse3, Rows 97 – 106, Columns B – D, are duplicates of Rows 83 – 92, Columns G – H.

Once confirmed, update `read_exp3_data.R` to use the revised file and re-run Experiment 3
(`exp3.{rds,csv}`, `exp3_fig4f_blup.{pdf,csv}`, `doc/exp3_analysis.{html,pdf}`, and `doc/analysis3.md`).

## Prompt for Revised Analysis

This analysis should follow the same procedure as `analysis2.md` rather than `analysis1.md`.
That is, there are repeated measures, or conditions, applied to each islet.
The conditions are 2.8, 8 and 16.7 mM glucose.
Modify analysis to perform this.
Once confirmed, update analysis scripts to use the revised goal and re-run Experiment 3
(`exp3.{rds,csv}`, `exp3_fig4f_blup.{pdf,csv}`, `doc/exp3_analysis.{html,pdf}`, and `doc/analysis3.md`).

## Methodology & Implementation

- **Data Extraction (`../R/read_exp3_data.R`):**
  - Updated to read sheet `"individual values"` (columns A–J only; columns after J ignored) from the revised workbook `../data/sent mark-Copy of cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx`.
  - Assigns mice vertically from Column A Excel serial dates (ignoring non-numeric block/run text annotations such as `f001`/`f003`), ignores empty cells, runs an automated duplicate-triplet check, and exports `../data/exp3.rds` and `../data/exp3.csv`.
  - **Revision audit:** Verified against the original workbook (`cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx`) that both Mouse 3 errors were properly removed — Rows `97–106` Cols `B–D` (which duplicated `M3 NDNB25` Rows `83–92` Cols `G–I`) and Rows `107–120` Cols `B–D` (which duplicated `M3 DMSO` Rows `83–96` Cols `B–D`) — with all remaining data cells in Rows `1–96` Cols `B–I` bit-for-bit identical and zero remaining duplicates.
- **Statistical Modeling (`../R/exp3_helpers.R`, `../R/run_exp3_analysis.R`):**
  - Follows the 3-step repeated-measures procedure of `analysis2.md` (`Fig4H` IBMX dose-response) on `log(value)` via REML (`nlme::lme`), with estimates back-transformed to geometric means and geometric mean ratios (`NDNB25 / DMSO`) in original EPAC ratio units:
  - **Step 1 (Overall Repeated-Measures GRCBD):** `log(value) ~ treatment * condition`, `random = ~ 1 | mouse_uid / islet_id`, selecting dose-specific variance (`varIdent(~ 1 | condition)`) and within-islet autocorrelation (`corAR1`) via REML LRT, and reporting Type III marginal $F$-values and $p$-values for `treatment`, `glucose`, and the **pure `treatment:glucose` interaction** (identical to sequential Type I for the highest-order interaction).
  - **Step 2 (Per-Glucose-Dose GRCBD):** Separate `log(value) ~ treatment`, `random = ~ 1 | mouse_uid` (+ `varIdent(~ 1 | treatment)` when LRT $p < 0.05$) at `2.8`, `8`, and `16.7` mM glucose, with Benjamini–Hochberg (BH) $p$-value adjustment across the 3 doses and `mouse × treatment` sensitivity checks (`df = 2`).
  - **Step 3 (Glucose Dose-Response Slope, Segment & Curvature Analysis over `log10(glucose_mM)`):** Two-stage islet-level linear slope (`log(value) ~ log10(glucose_mM)`, centered at `8` mM) via GRCBD LMM, islet-level segment contrasts (`8 vs 2.8` mM dip and `16.7 vs 8` mM rebound), plus one-stage joint random-slope LMM and quadratic curvature test (`I(log10_gluc_c^2)`).
- **Visualization & Exports:**
  - Standalone vector PDF of the log-log LMM BLUP-adjusted dose-response profile (`../figures/exp3_fig4f_blup.pdf`, `log10(glucose_mM)` vs. `log10(EPAC ratio)` in original units, Okabe–Ito mouse colors), per-dose semi-log BLUP SuperPlot (`../figures/exp3_fig4f_by_dose_blup.pdf`), standalone slope BLUP PDF (`../figures/exp3_fig4f_slope_blup.pdf`), 4-way normalization comparisons (`../figures/exp3_fig4f_superplot.png`, `../figures/exp3_fig4f_slope_superplot.png`), diagnostics (`../figures/exp3_diagnostics.png`), and tidy CSV exports (`../data/exp3_fig4f_blup.csv`, `../data/exp3_fig4f_slopes.csv`).
- **Empirical Results & Reports (local, gitignored):** See `../doc/analysis3.md` and rendered `../doc/exp3_analysis.{html,pdf}` (source: `../doc/exp3_analysis.qmd`).
