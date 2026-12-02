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

## Methodology & Implementation

- **Data Extraction (`../R/read_exp3_data.R`):** Reads sheet `"individual values"` from `../data/cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx`, assigns mice vertically from Column A Excel serial dates, excludes the bottom `TOTAL COUNT` summary row, flags/removes exact duplicate islet rows by default (`drop_duplicates = TRUE`, with a sensitivity check retaining them), and exports `../data/exp3.rds` and `../data/exp3.csv`.
- **Statistical Modeling (`../R/exp3_helpers.R`, `../R/run_exp3_analysis.R`):**
  - Modeled on `log(value)` via REML (`nlme::lme`), with estimates back-transformed to geometric means and geometric mean ratios (`NDNB25 / DMSO`) in original EPAC ratio units.
  - **Step 1 (Overall Repeated-Measures GRCBD):** `log(value) ~ treatment * condition`, `random = ~ 1 | mouse_uid / islet_id`, selecting dose-specific variance (`varIdent(~ 1 | condition)`) and within-islet autocorrelation (`corAR1`) via REML LRT, plus nested Excel `block` sensitivity check.
  - **Step 2 (Per-Glucose-Dose GRCBD):** Separate `log(value) ~ treatment`, `random = ~ 1 | mouse_uid` (+ `varIdent` check) at `2.8`, `8`, and `16.7` mM glucose, with Benjamini–Hochberg (BH) $p$-value adjustment across the 3 doses and `mouse × treatment` sensitivity checks (`df = 2`).
- **Visualization & Exports:** Standalone vector PDF of the per-dose LMM BLUP-adjusted SuperPlot (`../figures/exp3_fig4f_blup.pdf`, semi-log in original units, Okabe–Ito mouse colors), 4-way normalization comparison (`../figures/exp3_fig4f_superplot.png`), diagnostics (`../figures/exp3_diagnostics.png`), and tidy BLUP CSV (`../data/exp3_fig4f_blup.csv`).
- **Empirical Results & Reports (local, gitignored):** See `../doc/analysis3.md` and rendered `../doc/exp3_analysis.{html,pdf}` (source: `../doc/exp3_analysis.qmd`).
