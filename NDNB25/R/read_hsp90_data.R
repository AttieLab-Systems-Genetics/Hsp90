#' Normalize Excel Column Headers
#'
#' Replaces non-breaking spaces with regular spaces, strips stray underscores,
#' and collapses repeated whitespace.
#'
#' @param x Character vector of raw Excel column headers.
#' @return Character vector of normalized headers.
#' @export
normalize_header <- function(x) {
  x <- stringr::str_replace_all(x, "\u00a0", " ")
  x <- stringr::str_replace_all(x, "_", " ")
  stringr::str_squish(x)
}

#' Standardize Treatment Labels
#'
#' Maps raw workbook treatment codes (`DMSO`, `NDNB25`, `N25`, `ND25`) to
#' canonical labels (`DMSO`, `NDNB25`). Throws an error on unrecognized codes.
#'
#' @param x Character vector of raw treatment strings.
#' @return Character vector with canonical treatment labels.
#' @export
standardize_treatment <- function(x) {
  out <- dplyr::case_when(
    x == "DMSO" ~ "DMSO",
    x %in% c("NDNB25", "N25", "ND25") ~ "NDNB25",
    TRUE ~ NA_character_
  )
  if (any(is.na(out))) {
    bad <- unique(x[is.na(out)])
    stop("Unrecognized treatment label(s): ", paste(bad, collapse = ", "), call. = FALSE)
  }
  out
}

#' Decode Sheet Name Metadata
#'
#' Maps each expected sheet name in the HSP90 Excel workbook to its experiment,
#' figure panel, assay, and sensor metadata.
#'
#' @param sheet_name Single character string naming a sheet in the workbook.
#' @return A one-row tibble with columns `sheet_name`, `experiment`,
#'   `figure_panel`, `assay`, and `sensor`.
#' @export
decode_sheet_metadata <- function(sheet_name) {
  lookup <- tibble::tribble(
    ~sheet_name,                      ~experiment, ~figure_panel, ~assay,                  ~sensor,
    "Fig4B Ca duty cycle",            "exp1",      "Fig4B",       "Ca_duty_cycle",         NA_character_,
    "Fig4C Ca oscilation period",     "exp1",      "Fig4C",       "Ca_oscillation_period", NA_character_,
    "Fig4E cAMP 8G EPAC sensor",      "exp1",      "Fig4E",       "cAMP_8G",               "EPAC",
    "Fig4H IBMX dose",                "exp2",      "Fig4H",       "IBMX_dose",             "EPAC",
    "Fig4J PDE inhibitors EPAC",      "exp2",      "Fig4J",       "PDE_inhibitors",        "EPAC",
    "Fig4L PDE inhibitors Lyn-AKAR4", "exp2",      "Fig4L",       "PDE_inhibitors",        "Lyn-AKAR4"
  )
  res <- dplyr::filter(lookup, .data$sheet_name == !!sheet_name)
  if (nrow(res) != 1L) {
    stop("Unrecognized sheet name: ", sheet_name, call. = FALSE)
  }
  res
}

#' Assign Contiguous Row Block Indices
#'
#' Assigns an integer block index (`1, 2, ...`) to sorted Excel row numbers,
#' incrementing whenever there is at least one blank row gap.
#'
#' @param excel_rows Integer vector of Excel row numbers.
#' @return Integer vector of block indices matching `excel_rows`.
#' @export
assign_block_index <- function(excel_rows) {
  if (length(excel_rows) == 0L) {
    return(integer(0))
  }
  u_rows <- sort(unique(as.integer(excel_rows)))
  u_blocks <- cumsum(c(1L, diff(u_rows) > 1L))
  u_blocks[match(as.integer(excel_rows), u_rows)]
}

#' Read and Verify a Single Experiment 1 Sheet
#'
#' Extracts individual-mouse measurements from Sheets 1-3 (`Fig4B`, `Fig4C`,
#' `Fig4E`), parses optional Experiment 1 dates from Sheet 3 serial numbers,
#' excludes the `All` summary columns from the returned tibble, and verifies
#' that the pooled individual-mouse values exactly match the `All` columns.
#'
#' @param path Path to the HSP90 Excel workbook.
#' @param sheet_name Name of the Experiment 1 sheet to read.
#' @return A list with elements `data` (tidy tibble) and `verification`
#'   (one-row integrity summary tibble).
#' @export
read_exp1_sheet <- function(path, sheet_name) {
  meta <- decode_sheet_metadata(sheet_name)
  raw <- suppressMessages(
    readxl::read_excel(path, sheet = sheet_name, col_names = FALSE, col_types = "text")
  )
  raw_hdr <- as.character(unlist(raw[1L, ], use.names = FALSE))
  norm_hdr <- normalize_header(raw_hdr)
  body <- raw[-1L, , drop = FALSE]
  excel_rows <- seq_len(nrow(body)) + 1L

  # Identify column roles
  is_all_col <- !is.na(norm_hdr) & grepl("^All\\s+", norm_hdr)
  is_mouse_col <- !is.na(norm_hdr) & grepl("^M[0-9]+\\s+", norm_hdr)
  is_date_hdr <- !is.na(norm_hdr) & grepl("^[0-9]{5}$", norm_hdr)

  # Fail loudly if any unexpected header appears (ignoring blank/NA separator columns)
  non_empty_hdr <- which(!is.na(norm_hdr) & norm_hdr != "" & norm_hdr != "NA")
  unrecognized <- setdiff(non_empty_hdr, which(is_all_col | is_mouse_col | is_date_hdr))
  if (length(unrecognized) > 0L) {
    stop(
      "Unrecognized header(s) in sheet '", sheet_name, "': ",
      paste(norm_hdr[unrecognized], collapse = ", "),
      call. = FALSE
    )
  }

  # Extract optional per-mouse dates (Sheet 3 stores Excel serial date in col j-1 of Mk DMSO)
  date_by_mouse <- stats::setNames(as.Date(character(0)), character(0))
  mouse_cols <- which(is_mouse_col)
  exp1_pattern <- "^(M[0-9]+)\\s+(DMSO|NDNB25|N25|ND25)\\s+(.+)$"

  parsed_list <- purrr::map(mouse_cols, function(j) {
    h <- norm_hdr[j]
    m <- stringr::str_match(h, exp1_pattern)
    if (is.na(m[1L, 1L])) {
      stop("Failed to parse Experiment 1 header '", h, "' in sheet '", sheet_name, "'", call. = FALSE)
    }
    mouse_id <- m[1L, 2L]
    trt <- standardize_treatment(m[1L, 3L])
    measure_code <- m[1L, 4L]

    # Check immediate left column for Excel serial date when DMSO column
    col_date <- as.Date(NA)
    if (trt == "DMSO" && j > 1L && is_date_hdr[j - 1L]) {
      col_date <- as.Date(as.numeric(norm_hdr[j - 1L]), origin = "1899-12-30")
    }

    vals_chr <- body[[j]]
    keep <- !is.na(vals_chr) & stringr::str_squish(vals_chr) != ""
    vals_num <- suppressWarnings(as.numeric(vals_chr[keep]))
    if (any(is.na(vals_num))) {
      bad_rows <- excel_rows[keep][is.na(vals_num)]
      stop(
        "Non-numeric value(s) in sheet '", sheet_name, "', column '", h,
        "' at Excel row(s): ", paste(bad_rows, collapse = ", "),
        call. = FALSE
      )
    }
    kept_rows <- excel_rows[keep]
    tibble::tibble(
      figure_panel = meta$figure_panel,
      assay = meta$assay,
      measure_code = measure_code,
      sensor = meta$sensor,
      mouse = mouse_id,
      mouse_uid = paste(meta$figure_panel, mouse_id, sep = "_"),
      date = rep(col_date, length(kept_rows)),
      treatment = trt,
      block = assign_block_index(kept_rows),
      excel_row = as.integer(kept_rows),
      islet_id = paste(meta$figure_panel, mouse_id, trt, kept_rows, sep = "_"),
      value = vals_num
    )
  })

  out_df <- dplyr::bind_rows(parsed_list)

  # Propagate per-mouse date from DMSO column to NDNB25 column for the same mouse
  out_df <- out_df |>
    dplyr::group_by(.data$mouse_uid) |>
    dplyr::mutate(
      date = if (all(is.na(.data$date))) as.Date(NA) else dplyr::first(stats::na.omit(.data$date))
    ) |>
    dplyr::ungroup()

  # Integrity check against excluded `All` summary columns
  all_cols <- which(is_all_col)
  all_pattern <- "^All\\s+(DMSO|NDNB25|N25|ND25)\\s+(.+)$"
  all_checks <- purrr::map_lgl(all_cols, function(j) {
    h <- norm_hdr[j]
    m <- stringr::str_match(h, all_pattern)
    if (is.na(m[1L, 1L])) {
      stop("Failed to parse All-column header '", h, "' in sheet '", sheet_name, "'", call. = FALSE)
    }
    trt <- standardize_treatment(m[1L, 2L])
    vals_all <- sort(stats::na.omit(as.numeric(body[[j]])))
    vals_ind <- sort(out_df$value[out_df$treatment == trt])
    if (!identical(length(vals_all), length(vals_ind)) ||
        !isTRUE(all.equal(vals_all, vals_ind, tolerance = 1e-12))) {
      stop(
        "Integrity check failed for sheet '", sheet_name, "' (", trt, "): ",
        "All column (n=", length(vals_all), ") does not match pooled individual mice (n=",
        length(vals_ind), ").",
        call. = FALSE
      )
    }
    TRUE
  })

  verification <- tibble::tibble(
    sheet_name = sheet_name,
    figure_panel = meta$figure_panel,
    n_rows = nrow(out_df),
    n_mice = dplyr::n_distinct(out_df$mouse_uid),
    n_zeros = sum(out_df$value == 0),
    all_col_match = all(all_checks)
  )

  list(data = out_df, verification = verification)
}

#' Read and Verify a Single Experiment 2 Sheet
#'
#' Extracts repeated-measures islet measurements from Sheets 4-6 (`Fig4H`,
#' `Fig4J`, `Fig4L`), drops `NA` cells, and assigns aligned vertical block
#' indices at the `(figure_panel, mouse)` level.
#'
#' @param path Path to the HSP90 Excel workbook.
#' @param sheet_name Name of the Experiment 2 sheet to read.
#' @return A list with elements `data` (tidy tibble) and `verification`
#'   (one-row summary tibble).
#' @export
read_exp2_sheet <- function(path, sheet_name) {
  meta <- decode_sheet_metadata(sheet_name)
  raw <- suppressMessages(
    readxl::read_excel(path, sheet = sheet_name, col_names = FALSE, col_types = "text")
  )
  raw_hdr <- as.character(unlist(raw[1L, ], use.names = FALSE))
  norm_hdr <- normalize_header(raw_hdr)
  body <- raw[-1L, , drop = FALSE]
  excel_rows <- seq_len(nrow(body)) + 1L

  non_empty_hdr <- which(!is.na(norm_hdr) & norm_hdr != "" & norm_hdr != "NA")

  is_dose_sheet <- meta$figure_panel == "Fig4H"
  col_pattern <- if (is_dose_sheet) {
    "^(M[0-9]+)\\s+([0-9]+)\\s+(IBMX)\\s+(DMSO|ND25|NDNB25|N25)$"
  } else {
    "^(M[0-9]+)\\s+(MP10|ITI|Rol|Cil|IBMX)\\s+(EPAC|LynAKAR)\\s+(DMSO|ND25|NDNB25|N25)$"
  }

  parsed_list <- purrr::map(non_empty_hdr, function(j) {
    h <- norm_hdr[j]
    m <- stringr::str_match(h, col_pattern)
    if (is.na(m[1L, 1L])) {
      stop("Failed to parse Experiment 2 header '", h, "' in sheet '", sheet_name, "'", call. = FALSE)
    }
    mouse_id <- m[1L, 2L]
    if (is_dose_sheet) {
      dose_val <- as.numeric(m[1L, 3L])
      cond <- m[1L, 3L]
      sensor_val <- meta$sensor
      trt <- standardize_treatment(m[1L, 5L])
    } else {
      dose_val <- NA_real_
      cond <- m[1L, 3L]
      sensor_val <- ifelse(m[1L, 4L] == "LynAKAR", "Lyn-AKAR4", m[1L, 4L])
      trt <- standardize_treatment(m[1L, 5L])
    }

    vals_chr <- body[[j]]
    keep <- !is.na(vals_chr) & stringr::str_squish(vals_chr) != ""
    vals_num <- suppressWarnings(as.numeric(vals_chr[keep]))
    if (any(is.na(vals_num))) {
      bad_rows <- excel_rows[keep][is.na(vals_num)]
      stop(
        "Non-numeric value(s) in sheet '", sheet_name, "', column '", h,
        "' at Excel row(s): ", paste(bad_rows, collapse = ", "),
        call. = FALSE
      )
    }
    kept_rows <- excel_rows[keep]
    tibble::tibble(
      figure_panel = meta$figure_panel,
      assay = meta$assay,
      sensor = sensor_val,
      mouse = mouse_id,
      mouse_uid = paste(meta$figure_panel, mouse_id, sep = "_"),
      treatment = trt,
      excel_row = as.integer(kept_rows),
      islet_id = paste(meta$figure_panel, mouse_id, trt, kept_rows, sep = "_"),
      condition = cond,
      dose_uM = dose_val,
      value = vals_num
    )
  })

  out_df <- dplyr::bind_rows(parsed_list) |>
    dplyr::group_by(.data$mouse_uid) |>
    dplyr::mutate(block = assign_block_index(.data$excel_row)) |>
    dplyr::ungroup() |>
    dplyr::select(
      "figure_panel", "assay", "sensor", "mouse", "mouse_uid",
      "treatment", "block", "excel_row", "islet_id",
      "condition", "dose_uM", "value"
    )

  verification <- tibble::tibble(
    sheet_name = sheet_name,
    figure_panel = meta$figure_panel,
    n_rows = nrow(out_df),
    n_mice = dplyr::n_distinct(out_df$mouse_uid),
    n_islets = dplyr::n_distinct(out_df$islet_id),
    n_zeros = sum(out_df$value == 0),
    all_col_match = NA
  )

  list(data = out_df, verification = verification)
}

#' Read All HSP90 Experiment 1 and Experiment 2 Data
#'
#' Extracts and validates all 6 sheets from the HSP90 Excel workbook into two
#' tidy tibbles (`exp1` and `exp2`), optionally saving `.rds` and `.csv` files.
#'
#' @param path Path to the Excel workbook. Defaults to
#'   `"NDNB25/data/Individual mouse data for Fig4 B C E H J and L panels.xlsx"`.
#' @param output_dir Optional directory where `exp1.{rds,csv}` and
#'   `exp2.{rds,csv}` will be written when `write_files = TRUE`.
#' @param write_files Logical; if `TRUE`, writes `.rds` and `.csv` files to
#'   `output_dir`.
#' @return A list with elements `exp1`, `exp2`, and `verification`.
#' @export
read_hsp90_data <- function(
  path = "NDNB25/data/Individual mouse data for Fig4 B C E H J and L panels.xlsx",
  output_dir = "NDNB25/data",
  write_files = FALSE
) {
  if (!file.exists(path)) {
    stop("Workbook not found: ", path, call. = FALSE)
  }

  sheets <- readxl::excel_sheets(path)
  meta_all <- purrr::map_dfr(sheets, decode_sheet_metadata)

  exp1_sheets <- meta_all$sheet_name[meta_all$experiment == "exp1"]
  exp2_sheets <- meta_all$sheet_name[meta_all$experiment == "exp2"]

  exp1_res <- purrr::map(exp1_sheets, ~ read_exp1_sheet(path, .x))
  exp2_res <- purrr::map(exp2_sheets, ~ read_exp2_sheet(path, .x))

  exp1 <- purrr::map_dfr(exp1_res, "data") |>
    dplyr::mutate(
      figure_panel = factor(.data$figure_panel, levels = c("Fig4B", "Fig4C", "Fig4E")),
      treatment = factor(.data$treatment, levels = c("DMSO", "NDNB25"))
    )

  exp2 <- purrr::map_dfr(exp2_res, "data") |>
    dplyr::mutate(
      figure_panel = factor(.data$figure_panel, levels = c("Fig4H", "Fig4J", "Fig4L")),
      treatment = factor(.data$treatment, levels = c("DMSO", "NDNB25")),
      condition = factor(
        .data$condition,
        levels = c("3", "10", "30", "100", "300", "MP10", "ITI", "Rol", "Cil", "IBMX")
      )
    )

  verification <- dplyr::bind_rows(
    purrr::map_dfr(exp1_res, "verification"),
    purrr::map_dfr(exp2_res, "verification")
  )

  if (isTRUE(write_files)) {
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
    }
    saveRDS(exp1, file.path(output_dir, "exp1.rds"))
    readr::write_csv(exp1, file.path(output_dir, "exp1.csv"))
    saveRDS(exp2, file.path(output_dir, "exp2.rds"))
    readr::write_csv(exp2, file.path(output_dir, "exp2.csv"))
  }

  list(exp1 = exp1, exp2 = exp2, verification = verification)
}

if (sys.nframe() == 0L) {
  res <- read_hsp90_data(write_files = TRUE)
  cat("=== Verification Summary ===\n")
  print(as.data.frame(res$verification), row.names = FALSE)
  cat("\n=== exp1 Summary ===\n")
  cat(sprintf("Dimensions: %d rows x %d cols\n", nrow(res$exp1), ncol(res$exp1)))
  print(as.data.frame(
    res$exp1 |>
      dplyr::count(.data$figure_panel, .data$treatment, name = "n_obs")
  ), row.names = FALSE)
  cat("\n=== exp2 Summary ===\n")
  cat(sprintf("Dimensions: %d rows x %d cols\n", nrow(res$exp2), ncol(res$exp2)))
  print(as.data.frame(
    res$exp2 |>
      dplyr::group_by(.data$figure_panel, .data$treatment) |>
      dplyr::summarise(
        n_obs = dplyr::n(),
        n_islets = dplyr::n_distinct(.data$islet_id),
        n_blocks = dplyr::n_distinct(paste(.data$mouse_uid, .data$block)),
        .groups = "drop"
      )
  ), row.names = FALSE)
}
