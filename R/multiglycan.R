#' Read MultiGlycan-ESI merged LC peaks
#'
#' Import the main CSV from a label-free MultiGlycan-ESI search, one file
#' per sample. The file starts with the search parameters followed by the
#' merged LC peak table. The scan-level `_FullList.csv` and labeled
#' quantification tables have different units and are not accepted.
#'
#' The five counts are HexNAc, Hex, dHex, NeuAc and NeuGc. Peak values are
#' summed by composition within each run, including separated isomers.
#' An unobserved composition is missing. Explicit zeros are preserved.
#'
#' @param fp Paths or HTTP(S) URLs to MultiGlycan CSV files. Names identify
#'   samples. By default the sample is the basename from the `Raw Files`
#'   parameter without the `.raw` extension.
#' @param measure Sum `LC Peak Area` (the default) or `Peak Intensity`.
#'   Use the same measure and derivatization settings for all samples.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycomicSE()] with one row per glycan composition.
#' @examples
#' if (file.exists("run.csv")) {
#'   read_multiglycan("run.csv", measure = "area")
#' }
#' @export
read_multiglycan <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  measure = c("area", "intensity")
) {
  checkmate::assert_character(
    fp,
    min.len = 1L,
    min.chars = 1L,
    any.missing = FALSE
  )
  measure <- rlang::arg_match(measure)
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  runs <- lapply(unname(fp), .read_multiglycan_run, measure = measure)
  settings <- lapply(runs, "[[", "settings")
  if (length(unique(settings)) != 1L) {
    cli::cli_abort(
      "Inconsistent reduction or permethylation across MultiGlycan reports."
    )
  }
  samples <- names(fp)
  if (is.null(samples)) {
    samples <- vapply(runs, "[[", character(1), "sample")
  }
  samples <- .reader_samples(samples, sample_name_converter)
  values <- lapply(seq_along(runs), function(i) {
    peaks <- runs[[i]]$peaks
    peaks$sample <- rep(samples[i], nrow(peaks))
    peaks
  }) |>
    dplyr::bind_rows() |>
    dplyr::summarise(value = sum(.data$value), .by = c("composition", "sample"))
  out <- .aligned_features(
    values["composition"],
    values$sample,
    values$value,
    samples
  )
  vars <- out$var_info
  vars$glycan_composition <- .multiglycan_comp(vars$composition)
  info <- .process_sample_info(sample_info, samples)
  x <- .new_glycomic_se(out$expr_mat, info, vars, glycan_type)
  S4Vectors::metadata(x)$measure <- measure
  S4Vectors::metadata(x)$permethylated <- settings[[1]][["Permethylated"]]
  S4Vectors::metadata(x)$reduced <- settings[[1]][["Reduced Reducing End"]]
  x
}

.read_multiglycan_run <- function(fp, measure) {
  lines <- readr::read_lines(.read_file_input(fp, ".csv"))
  i <- which(startsWith(lines, "Start Time,End Time,"))
  key <- "HexNac-Hex-deHex-NeuAc-NeuGc"
  fields <- c(
    "Start Time",
    "End Time",
    "Start Scan Num",
    "End Scan Num",
    "Peak Intensity",
    "LC Peak Area",
    key,
    "Composition mono",
    "GU"
  )
  if (length(i) != 1L || !identical(lines[i], paste(fields, collapse = ","))) {
    cli::cli_abort("Expected a label-free MultiGlycan merged peak CSV.")
  }
  parameters <- lines[seq_len(i - 1L)]
  parameter <- function(name) {
    prefix <- paste0(name, ":")
    entry <- parameters[startsWith(parameters, prefix)]
    if (length(entry) != 1L) {
      cli::cli_abort("Expected one MultiGlycan {.val {name}} parameter.")
    }
    trimws(substring(entry, nchar(prefix) + 1L))
  }
  settings <- vapply(
    c("Reduced Reducing End", "Permethylated"),
    function(name) {
      value <- parameter(name)
      checkmate::assert_choice(value, c("True", "False"))
      value == "True"
    },
    logical(1)
  )
  sample <- basename(chartr("\\", "/", parameter("Raw Files")))
  sample <- sub("[.]raw$", "", sample, ignore.case = TRUE)
  data <- readr::read_csv(
    I(paste(lines[i:length(lines)], collapse = "\n")),
    col_types = "----ddc--",
    progress = FALSE
  )
  readr::stop_for_problems(data)
  column <- if (measure == "area") "LC Peak Area" else "Peak Intensity"
  checkmate::assert_numeric(
    data[[column]],
    lower = 0,
    finite = TRUE,
    any.missing = FALSE
  )
  list(
    sample = sample,
    settings = settings,
    peaks = tibble::tibble(composition = data[[key]], value = data[[column]])
  )
}

.multiglycan_comp <- function(x) {
  if (
    anyNA(x) ||
      !all(grepl("^(0|[1-9][0-9]*)(-(0|[1-9][0-9]*)){4}$", x)) ||
      any(x == "0-0-0-0-0")
  ) {
    cli::cli_abort(
      "Expected five MultiGlycan residue counts with a nonzero total."
    )
  }
  counts <- stringr::str_split_fixed(x, "-", 5L)
  .convert_pglyco3_comp(paste0(
    "N(",
    counts[, 1],
    ")H(",
    counts[, 2],
    ")F(",
    counts[, 3],
    ")A(",
    counts[, 4],
    ")G(",
    counts[, 5],
    ")"
  ))
}
