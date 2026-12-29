#' Read SimGlycan MS/MS glycan assignments
#'
#' Each acquisition in `File Name@@Scan No` is a sample. The binary assay
#' counts a candidate once per acquisition, even across repeated scans.
#' Distinct glycan IDs with the same composition remain separate.
#'
#' SimGlycan 4.5 reports include ranks and sequences. The unranked 5.60
#' XLS export (as in [PXD012459](https://www.ebi.ac.uk/pride/archive/projects/PXD012459))
#' has one sheet with headers on the second row. All reported matches
#' are included. Scans marked as having no results add no detections.
#'
#' @param fp One or more local paths or HTTP(S) URLs. Supply either
#'   tab-delimited SimGlycan 4.5 reports (CSV, TSV or TXT) or SimGlycan
#'   5.60 workbooks (XLS) in each call.
#' @param glycan_type Glycan class. For 4.5, inferred as `"N"` or
#'   `"O-GalNAc"` from a single class of assignments. The XLS export
#'   omits the class and defaults to `"others"`. Supply a known class
#'   such as `"N"` if it applies to the entire experiment.
#' @param max_rank For 4.5, include ranks up to this value, including
#'   ties. Defaults to 1. Omit this argument for unranked XLS reports.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycomicSE()] with a binary assay, `glycan_id`,
#'   raw `composition` and parsed `glycan_composition`. XLS reports supply
#'   the underivatized `molecular_formula` and leave `glycan_sequence`
#'   missing. A terminal Asn, Ser, Ser/Thr, Cer or PP-Dol attachment is
#'   recorded in `aglycone` and excluded from the glycan counts. If a
#'   component cannot be represented, the XLS detection and raw composition
#'   are retained with a warning and the entire parsed composition is missing.
#' @examples
#' if (file.exists("GGpReport4.5.csv")) {
#'   read_simglycan("GGpReport4.5.csv")
#' }
#' if (file.exists("LCMglycan1A.xls")) {
#'   read_simglycan("LCMglycan1A.xls")
#' }
#' @export
read_simglycan <- function(
  fp,
  sample_info = NULL,
  glycan_type = NULL,
  sample_name_converter = NULL,
  max_rank = 1L
) {
  checkmate::assert_character(
    fp,
    min.len = 1L,
    any.missing = FALSE,
    min.chars = 1L
  )
  xls <- grepl("[.]xls$", sub("[?#].*$", "", fp), ignore.case = TRUE)
  if (any(xls) && !all(xls)) {
    cli::cli_abort(
      "Read ranked SimGlycan reports and unranked XLS files separately."
    )
  }
  unranked <- all(xls)
  extra_types <- NULL
  if (unranked) {
    if (!missing(max_rank)) {
      cli::cli_abort("Omit {.arg max_rank} for unranked SimGlycan XLS files.")
    }
    if (is.null(glycan_type)) {
      glycan_type <- "others"
    }
    extra_types <- c("O", "HMO", "GSL", "GAG", "GPI", "others")
    data <- dplyr::bind_rows(lapply(unname(fp), .read_simglycan_xls))
    keep <- !is.na(data$glycan_id)
  } else {
    checkmate::assert_count(max_rank, positive = TRUE)
    data <- dplyr::bind_rows(lapply(unname(fp), .read_simglycan_df))
    keep <- data$rank <= max_rank
  }
  if (!any(keep)) {
    cli::cli_abort("No passing SimGlycan matches.")
  }
  # Keep an all-zero column for acquisitions without any matches.
  samples <- unique(data$sample)
  data <- data[keep, ]
  if (!unranked) {
    glycan_type <- .simglycan_ranked_type(data$class, glycan_type)
    data <- dplyr::select(data, -"rank", -"class")
  }
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter,
    extra_glycan_types = extra_types
  )
  hits <- dplyr::distinct(data)
  out <- .aligned_features(
    dplyr::select(hits, -"sample"),
    hits$sample,
    rep(1, nrow(hits)),
    samples,
    sample_name_converter
  )
  out$expr_mat[is.na(out$expr_mat)] <- 0
  vars <- out$var_info
  labels <- vars$composition
  if (unranked) {
    attachment <- "\\s*\\((Asn|Ser|Ser/Thr|Cer|PP-Dol)\\)1$"
    vars$aglycone <- stringr::str_match(labels, attachment)[, 2]
    labels <- sub(attachment, "", labels)
  }
  vars$glycan_composition <- .simglycan_composition(labels, unranked)
  x <- .new_glycomic_se(
    out$expr_mat,
    .process_sample_info(sample_info, colnames(out$expr_mat)),
    vars,
    glycan_type
  )
  S4Vectors::metadata(x)$quant_method <- "identification"
  x
}

.simglycan_ranked_type <- function(classes, glycan_type) {
  classes <- unique(classes)
  if (
    length(classes) != 1L ||
      !classes %in% c("Glycoprotein; N-glycan", "Glycoprotein; O-glycan")
  ) {
    cli::cli_abort("Expected a single N- or O-glycan class in SimGlycan.")
  }
  is_n <- classes == "Glycoprotein; N-glycan"
  if (is.null(glycan_type)) {
    return(if (is_n) "N" else "O-GalNAc")
  }
  checkmate::assert_string(glycan_type)
  if (is_n != (glycan_type == "N")) {
    cli::cli_abort("Inconsistent SimGlycan glycan class.")
  }
  glycan_type
}

.simglycan_runs <- function(df) {
  run <- stringr::str_match(df[["File Name@Scan No"]], "^(.+)@Scan[0-9]+@.+$")[,
    2
  ]
  checkmate::assert_character(run, any.missing = FALSE)
  run
}

.read_simglycan_xls <- function(fp) {
  fp <- .read_file_input(fp, ".xls")
  if (.is_http_url(fp)) {
    path <- tempfile(fileext = ".xls")
    on.exit(unlink(path), add = TRUE)
    curl::curl_download(fp, path, quiet = TRUE)
    fp <- path
  }
  if (length(readxl::excel_sheets(fp)) != 1L) {
    cli::cli_abort("Expected a single SimGlycan XLS worksheet.")
  }
  df <- readxl::read_xls(
    fp,
    skip = 1,
    col_types = "text",
    .name_repair = "minimal"
  )
  header <- names(df)[nzchar(names(df))]
  checkmate::assert_names(
    header,
    type = "unique",
    permutation.of = c(
      "File Name@Scan No",
      "Retention Time",
      "Precursor m/z",
      "Charge",
      "Precursor Intensity",
      "Glycan ID",
      "Composition",
      "Molecular Formula (Underivatized)",
      "Search Parameter"
    )
  )
  id <- df[["Glycan ID"]]
  empty <- id %in% c("No Results found.", "No Results Found")
  if (anyNA(id) || anyNA(df$Composition[!empty])) {
    cli::cli_abort("Incomplete SimGlycan assignment.")
  }
  id[empty] <- NA_character_
  tibble::tibble(
    sample = .simglycan_runs(df),
    glycan_id = id,
    composition = df$Composition,
    glycan_sequence = NA_character_,
    molecular_formula = df[["Molecular Formula (Underivatized)"]]
  )
}

.read_simglycan_df <- function(fp) {
  fp <- .read_file_input(fp, c(".csv", ".tsv", ".txt"))
  df <- readr::read_tsv(
    fp,
    skip = 1,
    quote = "",
    progress = FALSE,
    name_repair = "unique_quiet",
    col_types = readr::cols_only(
      `File Name@Scan No` = "c",
      `Glycan ID` = "c",
      Composition = "c",
      `Glycan Sequence` = "c",
      `Glycan Rank` = "i",
      Class = "c"
    )
  )
  readr::stop_for_problems(df)
  checkmate::assert_names(
    names(df),
    must.include = c(
      "File Name@Scan No",
      "Glycan ID",
      "Composition",
      "Glycan Sequence",
      "Glycan Rank",
      "Class"
    )
  )
  empty <- df[["Glycan ID"]] %in% "No Results Found"
  if (anyNA(df[!empty, ])) {
    cli::cli_abort("Incomplete SimGlycan assignment.")
  }
  ranks <- df[["Glycan Rank"]]
  checkmate::assert_integer(ranks[!empty], lower = 1L)
  ranks[empty] <- Inf
  tibble::tibble(
    sample = .simglycan_runs(df),
    rank = ranks,
    glycan_id = df[["Glycan ID"]],
    composition = df$Composition,
    glycan_sequence = df[["Glycan Sequence"]],
    class = df$Class
  )
}

.simglycan_composition <- function(x, unranked = FALSE) {
  mono <- glyrepr::available_monosaccharides()
  subs <- glyrepr::available_substituents()
  codes <- c(
    KDN = "Kdn",
    KDO = "Kdo",
    stats::setNames(glyrepr::convert_to_generic(mono), mono),
    stats::setNames(subs, subs)
  )
  pattern <- "\\(([A-Za-z0-9/-]+)\\)([0-9]+)"
  parts <- stringr::str_match_all(x, pattern)
  if (any(lengths(parts) == 0L) || any(nzchar(trimws(gsub(pattern, "", x))))) {
    cli::cli_abort("Unsupported SimGlycan composition.")
  }
  counts <- lapply(parts, \(p) {
    n <- as.integer(p[, 3])
    if (anyNA(n) || any(n < 1L)) {
      cli::cli_abort("Invalid SimGlycan counts.")
    }
    residues <- unname(codes[p[, 2]])
    if (anyNA(residues)) {
      return(NULL)
    }
    stats::setNames(n, residues)
  })
  n_missing <- sum(lengths(counts) == 0L)
  if (n_missing > 0L) {
    if (!unranked) {
      cli::cli_abort("Unsupported SimGlycan composition.")
    }
    cli::cli_warn(
      "Kept {n_missing} SimGlycan feature{?s} with unsupported components and missing parsed composition{?s}."
    )
  }
  glyrepr::as_glycan_composition(counts)
}
