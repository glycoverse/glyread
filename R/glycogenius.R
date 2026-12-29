#' Read GlycoGenius abundance tables
#'
#' Imports peak or composition CSVs with `Sample` and `Group` header
#' rows (the MetaboAnalyst export), or a results workbook containing
#' `Index references` and `Sample_*_Compositions_AUCs` sheets.
#' The workbook importer matches samples by sample number and reports
#' composition-level AUCs. Absent workbook entries remain missing.
#' CSV values, including explicit zeros, are retained as exported.
#'
#' Peak IDs and retention times are retained for peak-separated CSVs.
#' Slash-separated alternatives are kept as a single feature with a
#' missing composition. The original label is retained in `glycan`.
#' `Am` and `E` count toward NeuAc, `AmG` and `EG` toward NeuGc.
#' Internal standards are excluded.
#'
#' @param fp Local path or HTTP(S) URL to a CSV or XLSX export.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycomicSE()]. The source CSV group is included
#'   in `colData` as `glycogenius_group`.
#' @examples
#' if (file.exists("glycan_abundance_table.csv")) {
#'   read_glycogenius("glycan_abundance_table.csv")
#' }
#' @export
read_glycogenius <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL
) {
  fp <- .read_file_input(fp, c(".csv", ".xlsx"))
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  data <- if (grepl("[.]xlsx$", sub("[?#].*$", "", fp), ignore.case = TRUE)) {
    .read_glycogenius_workbook(fp)
  } else {
    .read_glycogenius_csv(fp)
  }
  samples <- .reader_samples(colnames(data$values), sample_name_converter)
  colnames(data$values) <- samples
  info <- .process_sample_info(sample_info, samples)
  if (!is.null(data$group)) {
    if ("glycogenius_group" %in% names(info)) {
      cli::cli_abort(
        "Reserved column {.field glycogenius_group} in sample information."
      )
    }
    info$glycogenius_group <- data$group[match(info$sample, samples)]
  }
  ids <- rownames(data$values)
  keep <- !grepl("^Internal Standard(_|$)", ids)
  vars <- .tidy_glycogenius(ids[keep])
  .new_glycomic_se(data$values[keep, , drop = FALSE], info, vars, glycan_type)
}

.read_glycogenius_csv <- function(fp) {
  df <- readr::read_csv(
    fp,
    col_types = readr::cols(.default = "c"),
    name_repair = "check_unique",
    progress = FALSE
  )
  readr::stop_for_problems(df)
  if (
    ncol(df) < 2 ||
      nrow(df) < 2 ||
      names(df)[1] != "Sample" ||
      !identical(df[[1]][1], "Group")
  ) {
    cli::cli_abort("Expected a GlycoGenius CSV with Sample and Group headers.")
  }
  group <- unlist(df[1, -1], use.names = FALSE)
  values <- as.matrix(df[-1, -1])
  rownames(values) <- df[[1]][-1]
  values <- matrix(
    .glycogenius_auc(values),
    nrow(values),
    dimnames = dimnames(values)
  )
  list(values = values, group = group)
}

.glycogenius_auc <- function(x) {
  values <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & !is.finite(values))) {
    cli::cli_abort("Invalid GlycoGenius abundance.")
  }
  values
}

.read_glycogenius_workbook <- function(fp) {
  if (.is_http_url(fp)) {
    path <- tempfile(fileext = ".xlsx")
    on.exit(unlink(path), add = TRUE)
    curl::curl_download(fp, path, quiet = TRUE)
    fp <- path
  }
  index <- readxl::read_xlsx(fp, sheet = "Index references", col_types = "text")
  checkmate::assert_names(
    names(index),
    must.include = c("Sample_Number", "File_Name")
  )
  checkmate::assert_character(
    index$Sample_Number,
    any.missing = FALSE,
    unique = TRUE
  )
  samples <- .reader_samples(index$File_Name)
  rows <- lapply(index$Sample_Number, function(id) {
    sheet <- paste0("Sample_", id, "_Compositions_AUCs")
    df <- readxl::read_xlsx(fp, sheet = sheet, col_types = "text")
    checkmate::assert_names(names(df), must.include = c("Glycan", "AUC"))
    tibble::tibble(
      glycan = df$Glycan,
      value = .glycogenius_auc(df$AUC),
      sample = rep(samples[match(id, index$Sample_Number)], nrow(df))
    )
  }) |>
    dplyr::bind_rows()
  out <- .aligned_features(rows["glycan"], rows$sample, rows$value, samples)
  rownames(out$expr_mat) <- out$var_info$glycan
  list(values = out$expr_mat)
}

.tidy_glycogenius <- function(ids) {
  checkmate::assert_character(
    ids,
    any.missing = FALSE,
    unique = TRUE,
    min.len = 1L
  )
  names_rt <- stringr::str_match(ids, "^([^_]+)(?:_([0-9]+(?:[.][0-9]+)?))?$")
  labels <- names_rt[, 2]
  ambiguous <- grepl("/", labels, fixed = TRUE)
  codes <- c(
    H = "Hex",
    N = "HexNAc",
    F = "dHex",
    S = "NeuAc",
    G = "NeuGc",
    X = "Xyl",
    Am = "NeuAc",
    E = "NeuAc",
    AmG = "NeuGc",
    EG = "NeuGc",
    HN = "HexN",
    UA = "HexA"
  )
  parts <- stringr::str_match_all(labels, "([A-Za-z]+)([0-9]+)")
  counts <- lapply(seq_along(ids), function(i) {
    if (ambiguous[i]) {
      return(NULL)
    }
    p <- parts[[i]]
    if (
      is.na(labels[i]) ||
        !nrow(p) ||
        any(!p[, 2] %in% names(codes)) ||
        paste0(p[, 1], collapse = "") != labels[i]
    ) {
      cli::cli_abort("Unsupported GlycoGenius label {.val {ids[i]}}.")
    }
    n <- stats::setNames(as.integer(p[, 3]), unname(codes[p[, 2]]))
    if (anyNA(n) || !any(n > 0)) {
      cli::cli_abort("Invalid GlycoGenius counts.")
    }
    n[n > 0]
  })
  if (any(ambiguous)) {
    cli::cli_warn(
      "Kept {sum(ambiguous)} ambiguous GlycoGenius features with missing compositions."
    )
  }
  tibble::tibble(
    variable = ids,
    glycan = labels,
    rt = as.numeric(names_rt[, 3]),
    glycan_composition = do.call(glyrepr::glycan_composition, counts)
  )
}
