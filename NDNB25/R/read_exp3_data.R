#' Read Experiment 3 (Fig4F: cAMP Glucose Dose-Response, EPAC Sensor) Data
#'
#' Extracts tidy long-format data from the revised workbook
#' `NDNB25/data/sent mark-Copy of cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx`
#' (columns A-J only; columns after J are ignored) and writes
#' `NDNB25/data/exp3.rds` and `NDNB25/data/exp3.csv`.
#'
#' Layout empirically verified from the revised workbook (cols A-J):
#' - Single sheet `"individual values"` (cols A-I hold the data; col J is empty).
#' - Row 1: treatment labels (`DMSO` in col B, `N25` in col G).
#' - Row 2: glucose concentrations (`2.8`, `8`, `16.7` mM) in cols B-D (`DMSO`)
#'   and cols G-I (`NDNB25`).
#' - Column A: Excel serial dates marking the start of each mouse's vertical block:
#'   `M1` (`2025-09-05`, row 3), `M2` (`2025-10-30`, row 46), `M3` (`2025-10-03`, row 67).
#'   Non-date text annotations in Column A (e.g., `f001`, `f003`) are ignored for
#'   mouse assignment.
#' - Revision verified against the original workbook: all 24 erroneous `M3 DMSO`
#'   duplicate rows (rows 97-106 matching `M3 NDNB25` rows 83-92, and rows 107-120
#'   matching `M3 DMSO` rows 83-96) were removed, leaving 154 unique islets
#'   (`83 DMSO`, `71 NDNB25`, 462 observations, 0 duplicates).

#' Read and tidy Experiment 3 (Fig4F) revised Excel sheet (cols A-J)
#'
#' @param path Path to the revised Fig4F Excel workbook.
#' @return A tidy tibble with one row per `(islet_id, glucose_mM)` observation.
read_exp3_data <- function(
  path = "NDNB25/data/sent mark-Copy of cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx"
) {
  raw <- readxl::read_excel(
    path = path,
    sheet = 1,
    col_names = FALSE,
    .name_repair = "minimal"
  )
  raw <- raw[, base::seq_len(base::min(10L, base::ncol(raw))), drop = FALSE]
  base::names(raw) <- base::paste0("C", base::seq_len(base::ncol(raw)))

  # Stop before any TOTAL COUNT summary row if present
  total_row <- base::which(base::toupper(base::trimws(raw$C1)) == "TOTAL COUNT")
  last_data_row <- if (base::length(total_row) > 0L) total_row[1] - 1L else base::nrow(raw)
  body <- raw[3:last_data_row, , drop = FALSE]
  body$excel_row <- base::seq.int(3L, last_data_row)

  # Parse mouse dates from Column A (ignoring non-numeric labels like f001/f003)
  date_num <- base::suppressWarnings(base::as.numeric(body$C1))
  is_date <- !base::is.na(date_num)
  mouse_idx <- base::cumsum(is_date)
  date_lookup <- base::as.Date(date_num[is_date], origin = "1899-12-30")

  body$mouse <- base::paste0("M", mouse_idx)
  body$date <- date_lookup[mouse_idx]

  extract_arm <- function(df_body, cols, trt_label) {
    sub <- df_body[, c("excel_row", "mouse", "date", cols), drop = FALSE]
    base::names(sub)[4:6] <- c("g_2.8", "g_8", "g_16.7")
    sub |>
      dplyr::mutate(
        dplyr::across(dplyr::starts_with("g_"), base::as.numeric),
        is_present = !base::is.na(g_2.8) | !base::is.na(g_8) | !base::is.na(g_16.7)
      ) |>
      dplyr::group_by(mouse) |>
      dplyr::mutate(
        block = base::cumsum(is_present & !dplyr::lag(is_present, default = FALSE))
      ) |>
      dplyr::ungroup() |>
      dplyr::filter(is_present) |>
      dplyr::select(-is_present) |>
      dplyr::mutate(treatment = trt_label)
  }

  wide_all <- dplyr::bind_rows(
    extract_arm(body, c("C2", "C3", "C4"), "DMSO"),
    extract_arm(body, c("C7", "C8", "C9"), "NDNB25")
  )

  # Automated integrity check: verify zero duplicate (2.8, 8, 16.7) triplets
  n_dups <- base::sum(base::duplicated(wide_all[, c("g_2.8", "g_8", "g_16.7")]))
  if (n_dups > 0L) {
    base::warning("Found ", n_dups, " duplicate islet triplets in revised Fig4F workbook.")
  }

  wide_all |>
    tidyr::pivot_longer(
      cols = c(g_2.8, g_8, g_16.7),
      names_to = "dose_key",
      values_to = "value"
    ) |>
    dplyr::filter(!base::is.na(value)) |>
    dplyr::mutate(
      figure_panel = base::factor("Fig4F", levels = "Fig4F"),
      assay = "cAMP_glucose_dose",
      sensor = "EPAC",
      mouse = base::factor(mouse, levels = c("M1", "M2", "M3")),
      mouse_uid = base::paste0("Fig4F_", mouse),
      treatment = stats::relevel(base::as.factor(treatment), ref = "DMSO"),
      glucose_mM = base::as.numeric(base::sub("^g_", "", dose_key)),
      condition = base::factor(
        base::sub("^g_", "", dose_key),
        levels = c("2.8", "8", "16.7")
      ),
      islet_id = base::paste0("Fig4F_", mouse, "_", treatment, "_", excel_row)
    ) |>
    dplyr::select(
      figure_panel, assay, sensor, mouse, mouse_uid, date,
      treatment, block, excel_row, islet_id, condition, glucose_mM,
      value
    )
}

if (base::sys.nframe() == 0L) {
  exp3 <- read_exp3_data()
  base::saveRDS(exp3, "NDNB25/data/exp3.rds")
  readr::write_csv(exp3, "NDNB25/data/exp3.csv")

  base::cat("Exported NDNB25/data/exp3.rds and NDNB25/data/exp3.csv\n")
  base::cat("Total observations:", base::nrow(exp3), "\n")
  base::cat("Unique islets:", dplyr::n_distinct(exp3$islet_id), "\n")
  base::print(base::table(exp3$mouse, exp3$treatment, exp3$condition))
}
