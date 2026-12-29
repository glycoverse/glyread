#' Read GlycoNote MS2 identification workbooks
#'
#' Imports the `Library` sheet of one or more `*-Glyconote-Result-MS2.xlsx`
#' files. Each row contains the total MS/MS intensity of a glycan across
#' matched spectra. These totals are distinct from MS1 peak areas.
#' Retention-time bins in the same sheet are not independent samples.
#' Features are matched by composition, source description and glycan
#' mass. A missing library entry yields a missing assay value.
#'
#' @param fp Character vector of local XLSX paths or HTTP(S) URLs, one per
#'   sample. Names, if supplied, identify the samples. Otherwise the file
#'   basename without the GlycoNote result suffix is used.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycomicSE()] containing total MS/MS intensities.
#' @examples
#' if (file.exists("sample-Glyconote-Result-MS2.xlsx")) {
#'   read_glyconote("sample-Glyconote-Result-MS2.xlsx")
#' }
#' @export
read_glyconote <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL
) {
  checkmate::assert_character(
    fp,
    any.missing = FALSE,
    min.len = 1L,
    min.chars = 1L
  )
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  samples <- names(fp)
  if (is.null(samples)) {
    samples <- utils::URLdecode(basename(sub("[?#].*$", "", fp)))
    samples <- sub(
      "(-Glyconote-Result-MS2)?[.]xlsx$",
      "",
      samples,
      ignore.case = TRUE
    )
  }
  samples <- .reader_samples(samples, sample_name_converter)
  rows <- lapply(seq_along(fp), function(i) {
    df <- .read_glyconote_df(fp[[i]])
    df$sample <- rep(samples[i], nrow(df))
    df
  }) |>
    dplyr::bind_rows()
  out <- .aligned_features(
    rows[c("composition", "description", "glycan_mass")],
    rows$sample,
    rows$value,
    samples
  )
  vars <- out$var_info
  vars$glycan_composition <- .convert_pglyco3_comp(vars$composition)
  .new_glycomic_se(
    out$expr_mat,
    .process_sample_info(sample_info, samples),
    vars,
    glycan_type
  )
}

.read_glyconote_df <- function(fp) {
  fp <- .read_file_input(fp, ".xlsx")
  if (.is_http_url(fp)) {
    path <- tempfile(fileext = ".xlsx")
    on.exit(unlink(path), add = TRUE)
    curl::curl_download(fp, path, quiet = TRUE)
    fp <- path
  }
  df <- readxl::read_xlsx(
    fp,
    sheet = "Library",
    range = readxl::cell_cols("A:D"),
    col_types = "text",
    .name_repair = "check_unique"
  )
  checkmate::assert_names(
    names(df),
    must.include = c("Description", "Glycan mass", "Total MS/MS intensity")
  )
  labels <- strsplit(trimws(names(df)[1]), "[[:space:]]+")[[1]]
  .tidy_glyconote(df, labels)
}

.tidy_glyconote <- function(df, labels) {
  keys <- c(Hex = "H", HexNAc = "N", dHex = "F", NeuAc = "A", NeuGc = "G")
  if (!all(labels %in% names(keys)) || anyDuplicated(labels)) {
    cli::cli_abort("Unsupported GlycoNote residue header.")
  }
  counts <- strsplit(df[[1]], "_", fixed = TRUE)
  if (
    any(!grepl("^[0-9]+(_[0-9]+)*$", df[[1]])) ||
      any(lengths(counts) != length(labels))
  ) {
    cli::cli_abort("Expected one count per GlycoNote residue.")
  }
  composition <- vapply(
    counts,
    function(x) {
      n <- as.integer(x)
      if (anyNA(n) || !any(n > 0L)) {
        cli::cli_abort("Invalid GlycoNote counts.")
      }
      codes <- unname(keys[labels])
      i <- order(codes)
      i <- i[n[i] > 0]
      paste0(codes[i], "(", n[i], ")", collapse = "")
    },
    character(1)
  )
  value <- suppressWarnings(as.numeric(df[["Total MS/MS intensity"]]))
  mass <- suppressWarnings(as.numeric(df[["Glycan mass"]]))
  checkmate::assert_numeric(
    value,
    any.missing = FALSE,
    finite = TRUE,
    lower = 0
  )
  checkmate::assert_numeric(mass, any.missing = FALSE, finite = TRUE, lower = 0)
  tibble::tibble(
    composition = composition,
    description = df$Description,
    glycan_mass = mass,
    value = value
  )
}
