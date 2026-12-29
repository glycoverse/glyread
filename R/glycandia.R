#' Read a GlycanDIA Finder combined composition table
#'
#' Imports `Glycan_composition_combined.csv` from the root of the
#' GlycanDIA Finder output directory. Each row is a compound and add-on
#' mass pair. Counts in the compound identifier refer to Hex, HexNAc,
#' dHex, NeuAc and optionally NeuGc, in that order. The library note
#' and mass offset are retained separately in the row metadata.
#'
#' @param fp Local path or HTTP(S) URL to the combined composition CSV.
#' @param ms_level Use the absolute summed heights of MS2 fragments
#'   (default) or MS1 precursors. Reported zeros are preserved.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycomicSE()] with one column per data file.
#' @examples
#' if (file.exists("Glycan_composition_combined.csv")) {
#'   read_glycandia("Glycan_composition_combined.csv", ms_level = "MS1")
#' }
#' @export
read_glycandia <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  ms_level = c("MS2", "MS1")
) {
  fp <- .read_file_input(fp, ".csv")
  ms_level <- rlang::arg_match(ms_level)
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  df <- .read_glycandia_df(fp)
  vars <- .tidy_glycandia(df)
  prefix <- paste0("Height (", ms_level, ")_Data File ")
  cols <- names(df)[startsWith(names(df), prefix)]
  if (!length(cols)) {
    cli::cli_abort(
      "No absolute {.val {ms_level}} height columns in the combined report."
    )
  }
  samples <- .reader_samples(
    substring(cols, nchar(prefix) + 1L),
    sample_name_converter
  )
  values <- as.matrix(df[cols])
  dimnames(values) <- list(vars$variable, samples)
  info <- .process_sample_info(sample_info, samples)
  x <- .new_glycomic_se(values, info, vars, glycan_type)
  S4Vectors::metadata(x)$ms_level <- ms_level
  x
}

.read_glycandia_df <- function(fp) {
  df <- readr::read_csv(
    fp,
    col_types = readr::cols(
      `Cpd-AddonMass` = "c",
      Note = "c",
      .default = "d"
    ),
    name_repair = "check_unique",
    progress = FALSE
  )
  readr::stop_for_problems(df)
  checkmate::assert_names(names(df), must.include = c("Cpd-AddonMass", "Note"))
  df
}

.tidy_glycandia <- function(df) {
  ids <- df[["Cpd-AddonMass"]]
  checkmate::assert_character(
    ids,
    min.len = 1L,
    any.missing = FALSE,
    unique = TRUE
  )
  parts <- stringr::str_match(
    ids,
    "^([0-9]+(?:_[0-9]+){3,4})-([+-]?[0-9]+(?:[.][0-9]+)?(?:[Ee][+-]?[0-9]+)?)$"
  )
  if (anyNA(parts)) {
    cli::cli_abort("Invalid GlycanDIA compound or add-on mass.")
  }
  counts <- lapply(strsplit(parts[, 2], "_", fixed = TRUE), function(x) {
    labels <- c("Hex", "HexNAc", "dHex", "NeuAc", "NeuGc")
    n <- stats::setNames(as.integer(x), labels[seq_along(x)])
    if (anyNA(n) || !any(n > 0)) {
      cli::cli_abort("Invalid glycan counts.")
    }
    n[n > 0]
  })
  tibble::tibble(
    variable = ids,
    glycan_composition = glyrepr::as_glycan_composition(counts),
    addon_mass = as.numeric(parts[, 3]),
    note = df$Note
  )
}
