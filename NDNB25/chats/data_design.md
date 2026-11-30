# Experiment and Data Design

## Experimental Design

### Experiment 1 (Sheets 1–3: `Fig4B`, `Fig4C`, `Fig4E`)

- **Mice**:
  - `Fig4B` (`Ca duty cycle`) and `Fig4C` (`Ca oscillation period`) each have **4 mice** (`M1` to `M4`).
  - `Fig4E` (`cAMP 8G EPAC sensor`) has **6 mice** (`M1` to `M6`) with recorded experiment dates (`2025-09-05`, `2025-10-30`, `2025-12-05`, `2025-12-19`, `2026-07-03`, `2026-07-17`).
- **Treatment & Nesting**: Islets from each mouse were isolated and randomly assigned to treatment (`NDNB25`, labeled `NDNB25`, `N25`, or `ND25` in the raw workbook) or vehicle control (`DMSO`). After a specified time, islets were measured for `Ca duty cycle` (`8 DC`), `Ca oscillation period` (`8 Period`), and `cAMP 8G EPAC sensor` (`8 cA`). Thus, islets are nested within mouse, and treatment was assigned to islet.
- **Cross-Panel Independence**: Because it is uncertain whether mice or islets are shared across panels (including between `Fig4B` and `Fig4C`), analysis treats mice and islets as distinct across all 6 figures using panel-scoped IDs (`mouse_uid = <figure_panel>_<mouse>`).

### Experiment 2 (Sheets 4–6: `Fig4H`, `Fig4J`, `Fig4L`)

- **Mice & Layout**: Layout is similar to Experiment 1, with **3 mice** (`M1` to `M3`) per sheet. Islets were isolated and randomly assigned to treatment (`NDNB25` vs `DMSO`).
- **Repeated Measures**: After a specified time, islets were subjected to a sequential series of 5 conditions over time, with three arrangements:
  - `Fig4H` — `IBMX dose` (`EPAC` sensor): `3`, `10`, `30`, `100`, `300` uM IBMX
  - `Fig4J` — `PDE inhibitors EPAC`: `MP10`, `ITI` (IT1214), `Rol`, `Cil`, `IBMX`
  - `Fig4L` — `PDE inhibitors Lyn-AKAR4`: `MP10`, `ITI` (IT1214), `Rol`, `Cil`, `IBMX`
- This is a repeated-measures experiment over time/conditions within islet, with islets nested within mouse (and treated as distinct mice across the 3 sheets via `mouse_uid`).

## Data Structure

Raw data are stored in `NDNB25/data/Individual mouse data for Fig4 B C E H J and L panels.xlsx` with one sheet per figure panel, and extracted into tidy R/CSV tables (`NDNB25/data/exp1.{rds,csv}` and `NDNB25/data/exp2.{rds,csv}`) via `NDNB25/R/read_hsp90_data.R`.

### General Workbook Layout & Empirically Verified Quirks

- Measurements for each mouse span several columns in a sheet, with alternating adjacent columns corresponding to `DMSO` vs `NDNB25`.
- Islets from a given mouse are assigned to a treatment and each recorded in one row (alternating columns contain different islets).
- Sheet names encode figure panel, assay, and (where applicable) sensor.
- **Workbook naming and formatting quirks**:
  - Treatment labels vary across sheets: `NDNB25` (Sheets 1–2), `N25` (Sheet 3), `ND25` (Sheets 4–6); all are standardized to `NDNB25`.
  - Sheet 2 name contains a typo: `Fig4C Ca oscilation period` (single `l`).
  - Sheets 5–6 headers use `ITI` (rather than `IT1214`), and Sheet 6 headers use `LynAKAR` (rather than `Lyn-AKAR4`).
  - Sheets 1–2 headers contain non-breaking spaces (`\u00a0`), and Sheet 3 headers have inconsistent underscores (`M1 _DMSO 8 cA` vs `M1_ N25 8 cA`).

### Experiment 1 (Sheets 1–3)

- Early columns (`All DMSO ...`, `All NDNB25/N25 ...`) are empirically verified exact duplicates of the pooled individual mouse columns (`M1`–`M4` for Sheets 1–2; `M1`–`M6` for Sheet 3). They are excluded from `exp1` and used for automated integrity verification.
- Column headers encode mouse ID, treatment, and measurement code (`8 DC`, `8 Period`, `8 cA`).
- In Sheet 3 (`Fig4E`), Row 1 of each `mouse k` label column stores an Excel serial date (`origin = "1899-12-30"`).
- In Sheets 1–2, `DC == 0` (25 islets total: 1 `DMSO`, 24 `NDNB25`) corresponds to `Period == NA` row-for-row for `M1`, `M2`, and `M4` (non-oscillating islets), whereas `M3 NDNB25` exhibits a row-order mismatch between Sheet 1 and Sheet 2 (identical block counts, but 6 `DC == 0` rows have non-NA `Period` and 6 `DC > 0` rows have `Period == NA`).

### Experiment 2 (Sheets 4–6)

- Column headers encode mouse ID, condition (dose + `IBMX` in Sheet 4; inhibitor + sensor in Sheets 5–6), and treatment (`DMSO` or `ND25`).
- Blank rows separate 1–3 contiguous vertical blocks per mouse whose starting Excel rows align across `DMSO` and `NDNB25`, captured as integer `block` (likely corresponding to imaging batches/runs).
- Within each `(figure_panel, mouse, treatment)`, non-NA row indices match 1-to-1 across all 5 conditions **except** in Sheet 5 (`Fig4J`) `M3`, where Block 1 (Excel rows 2–18: 8 `DMSO` and 17 `NDNB25` islets) has no `IBMX` measurements (`NA` rows are dropped from `exp2`).

## Data Dictionary

| Raw / Collaborator Term | Canonical Column (`exp1` / `exp2`) | Description |
| :--- | :--- | :--- |
| Sheet prefix (`Fig4B`..`Fig4L`) | `figure_panel` | Factor identifying the Figure 4 panel |
| Measurement / experiment type | `assay`, `measure_code` | Canonical assay name (`Ca_duty_cycle`, `IBMX_dose`, etc.) and raw code (`8 DC`, `8 Period`, `8 cA`) |
| Sensor (`EPAC`, `Lyn-AKAR4`) | `sensor` | Biosensor (`NA` for Ca2+ panels; `EPAC` for `Fig4E`, `Fig4H`, `Fig4J`; `Lyn-AKAR4` for `Fig4L`) |
| Mouse ID (`M1`..`M6`) | `mouse`, `mouse_uid` | Raw per-sheet label (`mouse`) and panel-scoped unique ID (`mouse_uid = <figure_panel>_<mouse>`) |
| Group (`DMSO`, `NDNB25`, `N25`, `ND25`) | `treatment` | Factor with reference level `DMSO` and treatment `NDNB25` |
| Vertical row block | `block` | Contiguous non-NA row block index separated by blank rows |
| Row position | `excel_row`, `islet_id` | Original Excel row number and unique islet ID (`<figure_panel>_<mouse>_<treatment>_<excel_row>`) |
| Condition / dose (`exp2`) | `condition`, `dose_uM` | Ordered factor of sequential conditions (`3`..`300` or `MP10`..`IBMX`) and numeric IBMX dose in uM |
| Excel serial date (`Fig4E`) | `date` | Experiment date (`Date`, populated for `Fig4E`, `NA` otherwise) |

## Open Questions for Collaborators

- **Raw vs. normalized values**: Confirm that all 6 sheets contain raw (un-normalized) values prior to Mark's mouse-level normalization.
- **Zeros and blanks**: Confirm that `0` in `Fig4B` (`Ca duty cycle`) represents non-oscillating islets (hence blank/missing `Period` in `Fig4C`), and that blank cells indicate missing values.
- **Vertical blocks**: Confirm whether blank-row spacing in Sheets 4–6 (and Sheets 1–3) corresponds to separate imaging batches/dishes of islets from the same mouse.
- **Missing `IBMX` in `Fig4J` `M3` Block 1**: Confirm whether `IBMX` was omitted or failed for that batch of 25 islets.
- **Mouse/islet identity across panels**: Confirm whether any mice or islets were shared across sheets (especially `Fig4B` vs `Fig4C`, and why `M3 NDNB25` row order differs between those two sheets).
