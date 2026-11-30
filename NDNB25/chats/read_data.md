# Read Data

## Prompt

- Data are in file `data/Individual mouse data for Fig4 B C E H J and L panels.xlsx` with separate sheets by parts of experiment.
- See `data_design.md` for description of experimental design and data structure.
- Develop a plan using `R` to extract data from all sheets.
  - Propose how to organize the extracted data frame.
  - Best to have separate data frames for experiments 1 and 2.
  - Specify how to decode column names and sheet names and how to incorporate their informationinto the final data frame.
- Ask me questions rather than make assumptions.
- Offer suggestions on how to improve `data_design.md`
- Record results of implementation in this file under `Results` section.

## Implementation Plan

### 1. Empirical Audit of the Excel Workbook

Inspection of `NDNB25/data/Individual mouse data for Fig4 B C E H J and L panels.xlsx` via `readxl` revealed several structural details that directly affect extraction and refine `NDNB25/chats/data_design.md`. **Confirmed**: treat mice as distinct across all 6 figures using a panel-scoped `mouse_uid`.

| Sheet # | Exact Sheet Name | Dim (rows × cols) | Mice | Treatment Labels | Notes & Anomalies |
| :--- | :--- | :---: | :--- | :--- | :--- |
| 1 | `Fig4B Ca duty cycle` | 175 × 23 | `M1`–`M4` | `DMSO`, `NDNB25` | Contains `All` columns (exact match to pooled `M1`–`M4`); non-breaking space (`\u00a0`) before `8 DC`; 25 zeros (1 DMSO, 24 NDNB25). |
| 2 | `Fig4C Ca oscilation period` | 176 × 23 | `M1`–`M4` | `DMSO`, `NDNB25` | Typo `oscilation` in sheet name; `All` columns exact match to pooled `M1`–`M4`; non-breaking space (`\u00a0`) before `8 Period`; 0 zeros. |
| 3 | `Fig4E cAMP 8G EPAC sensor` | 228 × 33 | **`M1`–`M6`** | `DMSO`, **`N25`** | **6 mice** (not 4); `All` columns exact match to pooled `M1`–`M6`; inconsistent underscores (`M1 _DMSO 8 cA`, `M1_ N25 8 cA`); Row 1 of each mouse label column holds an Excel serial date (`2025-09-05`, `2025-10-30`, `2025-12-05`, `2025-12-19`, `2026-07-03`, `2026-07-17`). |
| 4 | `Fig4H IBMX dose` | 48 × 34 | `M1`–`M3` | `DMSO`, `ND25` | 5 doses (`3`, `10`, `30`, `100`, `300` IBMX) × 2 treatments per mouse; `EPAC` sensor; identical non-NA row masks across all 5 doses within each `(mouse, treatment)`; 1–3 aligned vertical blocks separated by blank rows. |
| 5 | `Fig4J PDE inhibitors EPAC` | 61 × 34 | `M1`–`M3` | `DMSO`, `ND25` | 5 inhibitors (`MP10`, **`ITI`**, `Rol`, `Cil`, `IBMX`) × 2 treatments per mouse; 2–3 aligned vertical blocks. **Exception**: in `M3`, Block 1 (Excel rows 2–18) has **no `IBMX` values** (only Block 2, rows 20–33 / 20–29, has `IBMX`). |
| 6 | `Fig4L PDE inhibitors Lyn-AKAR4` | 59 × 34 | `M1`–`M3` | `DMSO`, `ND25` | 5 inhibitors (`MP10`, **`ITI`**, `Rol`, `Cil`, `IBMX`) × 2 treatments per mouse; header uses `LynAKAR` (no `-4`); identical non-NA row masks across all 5 inhibitors; 1–3 aligned vertical blocks. |

#### Additional Cross-Sheet Findings

- **`All` summary columns (Sheets 1–3)**: Empirically verified 100% identical (sorted values and counts) to the pooled individual mouse columns `M1`–`M4` (Sheets 1–2) and `M1`–`M6` (Sheet 3). **Confirmed**: exclude from final data frames and use as an automated integrity check.
- **Sheet 1 (`DC`) vs Sheet 2 (`Period`)**: For `M1`, `M2`, and `M4`, every row with `DC == 0` has `Period == NA` (with two `DC > 0` islets missing `Period`), whereas `M3 NDNB25` shows a row-order mismatch (counts match, but 6 `DC == 0` rows have non-NA `Period` and 6 `DC > 0` rows have `Period == NA`). **Confirmed**: Sheets 1 and 2 may or may not share mice/islets, so analysis treats them separately in long format using scoped `mouse_uid` (no cross-sheet row join).
- **Blank-row blocks (Sheets 4–6)**: Within every mouse, blank rows separate 1–3 contiguous vertical blocks whose **starting Excel rows align across `DMSO` and `ND25`** (e.g., Sheet 4 `M1`: rows 2 and 21; Sheet 4 `M3`: rows 2, 16, 35; Sheet 5 `M1`: rows 2, 20, 41), strongly suggesting batches / imaging runs.

### 2. Decoding Rules

#### Sheet Name Decoding

Each sheet name begins with a figure panel identifier (`Fig4[A-Z]`) followed by the assay/experiment description:

| Sheet Name | `experiment` | `figure_panel` | `assay` | `sensor` |
| :--- | :---: | :--- | :--- | :--- |
| `Fig4B Ca duty cycle` | `exp1` | `Fig4B` | `Ca_duty_cycle` | `NA` |
| `Fig4C Ca oscilation period` | `exp1` | `Fig4C` | `Ca_oscillation_period` | `NA` |
| `Fig4E cAMP 8G EPAC sensor` | `exp1` | `Fig4E` | `cAMP_8G` | `EPAC` |
| `Fig4H IBMX dose` | `exp2` | `Fig4H` | `IBMX_dose` | `EPAC` |
| `Fig4J PDE inhibitors EPAC` | `exp2` | `Fig4J` | `PDE_inhibitors` | `EPAC` |
| `Fig4L PDE inhibitors Lyn-AKAR4` | `exp2` | `Fig4L` | `PDE_inhibitors` | `Lyn-AKAR4` |

#### Column Name Decoding

Before regex parsing, normalize all headers by replacing non-breaking spaces (`\u00a0`) with regular spaces, collapsing whitespace, and removing stray underscores (`_`).

1. **Sheets 1–3 (Experiment 1)**
   - Skip empty separator columns and row-label columns (`all mice`, `mouse 1`, ...).
   - For Sheet 3, read Row 1 of each `mouse k` label column (`col_index - 1` of each `Mk DMSO` column) and convert the Excel serial integer via `as.Date(as.numeric(x), origin = "1899-12-30")`.
   - Exclude `All ...` columns from final data frames and use them for an automated integrity check; parse individual mouse headers with:
     - Regex: `^(M[0-9]+)\s+(DMSO|NDNB25|N25|ND25)\s+(.+)$`
     - Extracted fields: `mouse`, `treatment` (standardized to `DMSO` / `NDNB25`), `measure_code` (`8 DC`, `8 Period`, `8 cA`).
2. **Sheet 4 (Experiment 2 — IBMX dose)**
   - Skip empty separator columns.
   - Regex: `^(M[0-9]+)\s+([0-9]+)\s+(IBMX)\s+(DMSO|ND25)$`
   - Extracted fields: `mouse`, `dose_uM` (numeric: `3, 10, 30, 100, 300`), `condition` (ordered factor: `3, 10, 30, 100, 300`), `treatment` (`DMSO` / `NDNB25`). Assign `sensor = "EPAC"`.
3. **Sheets 5–6 (Experiment 2 — PDE inhibitors)**
   - Skip empty separator columns.
   - Regex: `^(M[0-9]+)\s+(MP10|ITI|Rol|Cil|IBMX)\s+(EPAC|LynAKAR)\s+(DMSO|ND25)$`
   - Extracted fields: `mouse`, `condition` (ordered factor: `MP10`, `ITI`, `Rol`, `Cil`, `IBMX`), `sensor` (`EPAC` or `Lyn-AKAR4`), `treatment` (`DMSO` / `NDNB25`).

### 3. Proposed Data Frame Organization

Two tidy (long-format) tibbles — `exp1` and `exp2` — ready for `tidyverse` summaries and `lme4`/`lmerTest` mixed-effects modeling, treating mice as distinct across all 6 figures via scoped `mouse_uid`:

#### `exp1` (Experiment 1: Sheets 1–3)

| Column | Type | Description |
| :--- | :--- | :--- |
| `figure_panel` | `factor` | `Fig4B`, `Fig4C`, `Fig4E` |
| `assay` | `character` | `Ca_duty_cycle`, `Ca_oscillation_period`, `cAMP_8G` |
| `measure_code` | `character` | Raw code: `8 DC`, `8 Period`, `8 cA` |
| `sensor` | `character` | `NA` for Fig4B/4C; `EPAC` for Fig4E |
| `mouse` | `character` | `M1`–`M4` (Fig4B/4C), `M1`–`M6` (Fig4E) |
| `mouse_uid` | `character` | `paste(figure_panel, mouse, sep = "_")` (distinct across all sheets) |
| `date` | `Date` | Experiment date from Sheet 3 serial numbers (`NA` for Sheets 1–2) |
| `treatment` | `factor` | `DMSO` (reference), `NDNB25` |
| `block` | `integer` | Contiguous non-NA row block index within `(figure_panel, mouse, treatment)` |
| `excel_row` | `integer` | Original Excel row number (2..max) for traceability |
| `islet_id` | `character` | `paste(figure_panel, mouse, treatment, excel_row, sep = "_")` |
| `value` | `numeric` | Raw measurement value (zeros retained; blank cells omitted) |

#### `exp2` (Experiment 2: Sheets 4–6)

| Column | Type | Description |
| :--- | :--- | :--- |
| `figure_panel` | `factor` | `Fig4H`, `Fig4J`, `Fig4L` |
| `assay` | `character` | `IBMX_dose`, `PDE_inhibitors` |
| `sensor` | `character` | `EPAC` (Fig4H, Fig4J), `Lyn-AKAR4` (Fig4L) |
| `mouse` | `character` | `M1`–`M3` (as labeled in each sheet) |
| `mouse_uid` | `character` | `paste(figure_panel, mouse, sep = "_")` (distinct across all sheets) |
| `treatment` | `factor` | `DMSO` (reference), `NDNB25` |
| `block` | `integer` | Aligned vertical block index (`1`, `2`, `3`) within `(figure_panel, mouse)` |
| `excel_row` | `integer` | Original Excel row number — links the 5 repeated-measures conditions for the same islet |
| `islet_id` | `character` | `paste(figure_panel, mouse, treatment, excel_row, sep = "_")` |
| `condition` | `factor` | Ordered in experimental sequence (`3`, `10`, `30`, `100`, `300` for Fig4H; `MP10`, `ITI`, `Rol`, `Cil`, `IBMX` for Fig4J/4L) |
| `dose_uM` | `numeric` | `3, 10, 30, 100, 300` for Fig4H; `NA` for Fig4J/4L |
| `value` | `numeric` | Raw measurement value (`NA` / blank cells dropped, including missing `M3 IBMX` Block 1 in Fig4J) |

### 4. Implementation & Verification Steps

1. Write modular, explicitly namespaced (`readxl::`, `dplyr::`, `tidyr::`, `stringr::`, `purrr::`, `readr::`, `tibble::`) R extraction functions in `NDNB25/R/read_hsp90_data.R` (mirroring `GTT/R/`) with `roxygen2` docstrings.
2. Run automated verification checks via `Rscript`:
   - Confirm every non-empty column header matches an expected regex pattern (fail loudly on unrecognized columns).
   - Assert exact value equality between pooled `M1`–`Mk` and the excluded `All` columns in Sheets 1–3.
   - Verify per-mouse, per-treatment, per-condition counts and `NA`/zero counts against the raw Excel sheet.
3. Save clean outputs in `NDNB25/data/` (`exp1.rds`, `exp1.csv`, `exp2.rds`, `exp2.csv`).
4. Update `NDNB25/chats/data_design.md` and record extraction summary tables, verification output, and file paths under `## Results` below.

### 5. Suggested Improvements to `NDNB25/chats/data_design.md`

1. **Update Experiment 1 mouse count & dates**: Note that Sheet 3 (`Fig4E cAMP 8G EPAC sensor`) has **6 mice (`M1`–`M6`)** with recorded experiment dates (`2025-09-05` through `2026-07-17`), whereas Sheets 1–2 (`Fig4B`, `Fig4C`) have **4 mice (`M1`–`M4`)** without dates.
2. **Document exact workbook naming quirks**:
   - Treatment labels vary across sheets: `NDNB25` (Sheets 1–2), `N25` (Sheet 3), `ND25` (Sheets 4–6).
   - Sheet 2 sheet name spelling: `Fig4C Ca oscilation period` (one `l`).
   - Sheet 5 & 6 inhibitor label: `ITI` in Excel headers (rather than `IT1214`); Sheet 6 header uses `LynAKAR` (rather than `Lyn-AKAR4`); Sheet 4 (`Fig4H`) uses the `EPAC` sensor.
   - Hidden formatting quirks: non-breaking spaces (`\u00a0`) in Sheets 1–2 headers; inconsistent underscores (`M1 _DMSO` vs `M1_ N25`) in Sheet 3.
3. **Document empirically verified structure & analysis policy**:
   - Mice are treated as distinct across all 6 figures (`mouse_uid = <figure_panel>_<mouse>`), including Sheets 1 and 2.
   - `All` columns in Sheets 1–3 are exact copies of the pooled individual mouse columns (used for integrity checks, excluded from analysis data frames).
   - Blank-row gaps in Sheets 4–6 align horizontally between `DMSO` and `ND25` within each mouse (1–3 blocks per mouse), and Sheet 5 `M3` Block 1 is missing `IBMX` data.
   - Note the `M3 NDNB25` row-order discrepancy between Sheet 1 (`DC == 0`) and Sheet 2 (`Period == NA`).
4. **Add a Data Dictionary / Terminology table**: Map collaborator/spreadsheet terms (`group`, `condition`, `type`, blank-row blocks) to canonical R column names (`treatment`, `condition`/`dose_uM`, `assay`/`sensor`, `block`).
5. **Separate Confirmed Design Facts from Open Questions**: Move collaborator questions into a dedicated `## Open Questions` section so answers from Mark/Donnie/Nancy can be checked off and promoted into the main design narrative cleanly.

### 6. Resolved Implementation Decisions

1. **Canonical treatment label**: Standardize `NDNB25` / `N25` / `ND25` to `NDNB25` (`DMSO` as reference level).
2. **Missing `IBMX` block in Sheet 5 (`Fig4J`, `M3` Block 1)**: Drop `NA` rows (only observed values retained).
3. **Code, outputs, and docs**: Implement `NDNB25/R/read_hsp90_data.R`, write both `.rds` and `.csv` outputs (`NDNB25/data/exp1.{rds,csv}`, `NDNB25/data/exp2.{rds,csv}`), and update `NDNB25/chats/data_design.md`.

## Results

### Files Created & Updated

- **Extraction script / functions**: `NDNB25/R/read_hsp90_data.R`
  - Functions: `normalize_header()`, `standardize_treatment()`, `decode_sheet_metadata()`, `assign_block_index()`, `read_exp1_sheet()`, `read_exp2_sheet()`, `read_hsp90_data()`.
- **Extracted datasets**:
  - `NDNB25/data/exp1.rds` and `NDNB25/data/exp1.csv` (**946 rows × 12 columns**)
  - `NDNB25/data/exp2.rds` and `NDNB25/data/exp2.csv` (**2,955 rows × 12 columns**)
- **Design documentation updated**: `NDNB25/chats/data_design.md`

### Verification Summary (`Rscript NDNB25/R/read_hsp90_data.R`)

| Sheet Name | `figure_panel` | `n_rows` | `n_mice` | `n_islets` | `n_zeros` | `all_col_match` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `Fig4B Ca duty cycle` | `Fig4B` | 307 | 4 | — | 25 | `TRUE` |
| `Fig4C Ca oscilation period` | `Fig4C` | 280 | 4 | — | 0 | `TRUE` |
| `Fig4E cAMP 8G EPAC sensor` | `Fig4E` | 359 | 6 | — | 0 | `TRUE` |
| `Fig4H IBMX dose` | `Fig4H` | 935 | 3 | 187 | 0 | `NA` |
| `Fig4J PDE inhibitors EPAC` | `Fig4J` | 1,010 | 3 | 207 | 0 | `NA` |
| `Fig4L PDE inhibitors Lyn-AKAR4` | `Fig4L` | 1,010 | 3 | 202 | 0 | `NA` |

### Breakdown by Panel & Treatment

#### `exp1` (946 rows × 12 cols)

| `figure_panel` | `DMSO` (`n_obs`) | `NDNB25` (`n_obs`) | Total |
| :--- | :---: | :---: | :---: |
| `Fig4B` | 162 | 145 | 307 |
| `Fig4C` | 160 | 120 | 280 |
| `Fig4E` | 175 | 184 | 359 |

#### `exp2` (2,955 rows × 12 cols)

| `figure_panel` | `treatment` | `n_obs` | `n_islets` | `n_blocks` |
| :--- | :--- | :---: | :---: | :---: |
| `Fig4H` | `DMSO` | 455 | 91 | 6 |
| `Fig4H` | `NDNB25` | 480 | 96 | 6 |
| `Fig4J` | `DMSO` | 502 | 102 | 7 |
| `Fig4J` | `NDNB25` | 508 | 105 | 7 |
| `Fig4L` | `DMSO` | 495 | 99 | 6 |
| `Fig4L` | `NDNB25` | 515 | 103 | 6 |

### Additional Checks Passed

- All `All` summary columns in Sheets 1–3 matched the pooled individual-mouse observations (`tolerance = 1e-12`) and were excluded from `exp1`.
- `Fig4E` Excel serial dates (`2025-09-05` to `2026-07-17`) parsed and propagated cleanly to both `DMSO` and `NDNB25` rows for `Fig4E_M1`–`Fig4E_M6`.
- `Fig4H` assigned `sensor = "EPAC"`.
- In `Fig4J` `M3`, aligned mouse-level block indexing correctly assigned `IBMX` (`DMSO` n = 14, `NDNB25` n = 10) to `block = 2`, while dropping the 25 missing `IBMX` cells from `block = 1` (`207 × 5 − 25 = 1,010` rows).
- `.rds` and `.csv` round-trip dimension and schema checks passed with zero unexpected `NA` values.
