#' Read a MassyTools glycan area summary
#'
#' Imports the absolute `Intensities (Area)` or `Background Subtracted
#' Intensities (Area)` section of a tab-separated `*_summary.txt` report.
#' Samples are spectra. Each analyte and charge state remains a separate
#' feature. Relative intensities and quality metrics are excluded.
#'
#' The reader expects the MassyTools building blocks H (Hex), N (HexNAc),
#' F (Fuc), S (NeuAc), E (ethylated NeuAc), L (lactonized NeuAc) and
#' M (methylated NeuAc). It retains the analyte label and derivatization
#' counts in the row data and combines all forms of NeuAc for composition.
#' Negative background-corrected values are set to `NA` with a warning
#' because the abundance assay requires nonnegative values.
#'
#' @param fp Local path or HTTP(S) URL to the MassyTools TXT summary.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycomicSE()] of absolute peak areas. The
#'   `background_subtracted` metadata field identifies the section used.
#' @examples
#' if (file.exists("run_summary.txt")) {
#'   read_massytools("run_summary.txt")
#' }
#' @export
read_massytools <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL
) {
  fp <- .read_file_input(fp, c(".txt", ".tsv"))
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  lines <- readr::read_lines(fp)
  header <- sub("\t.*", "", lines)
  idx <- which(
    header %in%
      c("Intensities (Area)", "Background Subtracted Intensities (Area)")
  )
  if (!"MassyTools Metadata" %in% header || length(idx) != 1L) {
    cli::cli_abort("Expected one absolute MassyTools area section.")
  }
  corrected <- startsWith(header[idx], "Background")
  block <- .intensity_block(lines, idx, "Exact m/z", corrected)
  labels <- stringr::str_match(
    block$labels,
    "^([A-Za-z0-9]+) \\[([1-9][0-9]*)z\\]$"
  )
  mz <- suppressWarnings(as.numeric(block$annotations[1, ]))
  checkmate::assert_numeric(mz, any.missing = FALSE, finite = TRUE, lower = 0)
  if (anyNA(labels)) {
    cli::cli_abort("Expected MassyTools analyte labels with charge states.")
  }
  vars <- .massytools_analytes(labels[, 2])
  vars$variable <- block$labels
  vars$charge <- as.integer(labels[, 3])
  vars$mz <- mz
  mat <- block$values
  colnames(mat) <- .reader_samples(colnames(mat), sample_name_converter)
  info <- .process_sample_info(sample_info, colnames(mat))
  x <- .new_glycomic_se(mat, info, vars, glycan_type)
  S4Vectors::metadata(x)$background_subtracted <- corrected
  x
}

.massytools_analytes <- function(x) {
  if (
    any(!grepl("^([HNFSELM][0-9]+)+$", x)) || any(grepl("([HNFSELM]).*\\1", x))
  ) {
    cli::cli_abort("Unsupported MassyTools glycan building blocks.")
  }
  count <- function(letter) {
    n <- stringr::str_match(x, paste0(letter, "([0-9]+)"))[, 2]
    as.integer(ifelse(is.na(n), "0", n))
  }
  nE <- count("E")
  nL <- count("L")
  nM <- count("M")
  total <- count("S") + nE + nL + nM
  code <- paste0(
    "H(",
    count("H"),
    ")N(",
    count("N"),
    ")F(",
    count("F"),
    ")A(",
    total,
    ")"
  )
  tibble::tibble(
    analyte = x,
    nE = nE,
    nL = nL,
    nM = nM,
    glycan_composition = .convert_pglyco3_comp(code)
  )
}

# A section has one header, fixed annotation rows and one row per spectrum.
# Blank cells within a row are distinct from a blank section separator.
.intensity_block <- function(lines, start, annotations, corrected) {
  remaining <- lines[seq.int(start, length(lines))]
  n <- match(TRUE, trimws(remaining) == "", nomatch = length(remaining) + 1L) -
    1L
  if (n < length(annotations) + 2L) {
    cli::cli_abort("Empty intensity section.")
  }
  rows <- stringr::str_split(remaining[seq_len(n)], "\t")
  if (length(rows[[1]]) < 2L || any(lengths(rows) != length(rows[[1]]))) {
    cli::cli_abort("Inconsistent intensity section width.")
  }
  data <- do.call(rbind, rows)
  meta <- 1L + seq_along(annotations)
  if (!all(data[meta, 1] == annotations)) {
    cli::cli_abort("Unexpected intensity annotation rows.")
  }
  labels <- data[1, -1]
  checkmate::assert_character(labels, unique = TRUE, min.chars = 1L)
  data_rows <- data[-c(1, meta), , drop = FALSE]
  samples <- .reader_samples(data_rows[, 1])
  raw <- trimws(data_rows[, -1, drop = FALSE])
  value <- suppressWarnings(as.numeric(raw))
  if (any(!is.finite(value) & !raw %in% c("", "NA"))) {
    cli::cli_abort("Invalid intensity in summary.")
  }
  negative <- which(value < 0)
  if (length(negative)) {
    if (!corrected) {
      cli::cli_abort("Negative intensity in an uncorrected summary.")
    }
    cli::cli_warn(
      "Set {length(negative)} negative background-corrected value{?s} to NA."
    )
    value[negative] <- NA_real_
  }
  mat <- t(matrix(
    value,
    nrow = length(samples),
    dimnames = list(samples, labels)
  ))
  list(
    labels = labels,
    annotations = data[meta, -1, drop = FALSE],
    values = mat
  )
}
