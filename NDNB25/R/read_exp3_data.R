#' Read Experiment 3 (Fig4F: cAMP Glucose Dose-Response, EPAC Sensor) Data
#'
#' Extracts tidy long-format data from
#' `NDNB25/data/cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx`
#' and writes `NDNB25/data/exp3.rds` and `NDNB25/data/exp3.csv`.
#'
#' Layout empirically verified from the workbook:
#' - Single sheet `"individual values"` (122 rows x 9 cols).
#' - Row 1: treatment labels (`DMSO` in col B, `N25` in col G).
#' - Row 2: glucose concentrations (`2.8`, `8`, `16.7` mM) in cols B-D (`DMSO`)
#'   and cols G-I (`NDNB25`).
#' - Column A: Excel serial dates marking the start of each mouse's vertical block:
#'   `M1` (`2025-09-05`, row 3), `M2` (`2025-10-30`, row 46), `M3` (`2025-10-03`, row 67).
#' - Row 122: `"TOTAL COUNT"` summary row (excluded).
#' - Data quality flag: rows 107-120 of `M3 DMSO` are a bit-for-bit duplicate of
#'   rows 83-96 (14 islets). By default `drop_duplicates = TRUE` removes these
#'   14 exact duplicate rows while flagging them in `attr(df, "duplicate_rows")`.

#' Read and tidy Experiment 3 (Fig4F) Excel sheet
#'
#' @param path Path to the Fig4F Excel workbook.
#' @param drop_duplicates Logical; if TRUE (default), removes the 14 exact
#'   duplicate islet rows (rows 107-120) in `M3 DMSO`.
#' @return A tidy tibble with one row per `(islet_id, glucose_mM)` observation.
read_exp3_data <- function(
  path = "NDNB25/data/cAMP - Glucose Dose-Response for EPAC sensor - individual values.xlsx",
  drop_duplicates = TRUE
) {
  raw <- readxl::read_excel(
    path = path,
    sheet = 1,
    col_names = FALSE,
    .name_repair = "minimal"
  )
  base::names(raw) <- base::paste0("C", base::seq_len(base::ncol(raw)))

  # Stop before the TOTAL COUNT summary row
  total_row <- base::which(base::toupper(base::trimws(raw$C1)) == "TOTAL COUNT")
  last_data_row <- if (base::length(total_row) > 0L) total_row[1] - 1L else base::nrow(raw)
  body <- raw[3:last_data_row, , drop = FALSE]
  body$excel_row <- base::seq.int(3L, last_data_row)

  # Parse mouse dates from Column A and fill downward
  date_num <- base::suppressWarnings(base::as.numeric(body$C1))
  is_date <- !base::is.na(date_num)
  mouse_idx <- base::cumsum(is_date)
  date_lookup <- base::as.Date(date_num[is_date], origin = "1899-12-30")

  body$mouse <- base::paste0("M", mouse_idx)
  body$date <- date_lookup[mouse_idx]

  extract_arm <- function(df_body, cols, trt_label) {
    sub <- df_body[, c("excel_row", "mouse", "date", cols), drop = FALSE]
    base::names(sub)[4:6] <- c("g_2.8", "g_8", "g_16.7")
    sub <- sub |>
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
      dplyr::mutate(
        treatment = trt_label,
        is_exact_dup = base::duplicated(dplyr::pick(mouse, g_2.8, g_8, g_16.7))
      )
    sub
  }

  wide_all <- dplyr::bind_rows(
    extract_arm(body, c("C2", "C3", "C4"), "DMSO"),
    extract_arm(body, c("C7", "C8", "C9"), "NDNB25")
  )

  dup_rows <- wide_all |>
    dplyr::filter(is_exact_dup) |>
    dplyr::pull(excel_row)

  if (drop_duplicates) {
    wide_all <- wide_all |> dplyr::filter(!is_exact_dup)
  }

  tidy_df <- wide_all |>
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
      value, is_exact_dup
    )

  base::attr(tidy_df, "duplicate_rows") <- dup_rows
  tidy_df
}

if (base::sys.nframe() == 0L) {
  exp3 <- read_exp3_data(drop_duplicates = TRUE)
  base::saveRDS(exp3, "NDNB25/data/exp3.rds")
  readr::write_csv(exp3, "NDNB25/data/exp3.csv")

  base::cat("Exported NDNB25/data/exp3.rds and NDNB25/data/exp3.csv\n")
  base::cat("Total observations:", base::nrow(exp3), "\n")
  base::cat("Unique islets:", dplyr::n_distinct(exp3$islet_id), "\n")
  base::cat("Dropped exact duplicate Excel rows (M3 DMSO):",
            base::paste(base::attr(exp3, "duplicate_rows"), collapse = ", "), "\n")
  base::print(base::table(exp3$mouse, exp3$treatment, exp3$condition))
}
