#' Read LaCyTools targeted glycopeptide summaries
#'
#' Imports charge-specific `Absolute Intensity (Background Subtracted, z+)`
#' sections. Each analyte and charge state is a separate feature. Empty
#' cells and negative corrected intensities are missing, with a warning
#' for negative values. Relative intensities, noise and other quality
#' sections are excluded.
#'
#' Analyte labels must contain a peptide block followed by the glycan,
#' as in `IgGI1H5N4F1S2`. The glycan begins with H and N and can include
#' F (Fuc) and S (NeuAc). The peptide block is retained in `target`. Without
#' a target map, `protein` contains the block label and `protein_site` is
#' missing. The reader does not infer accessions or sites from labels.
#'
#' @param fp Local path or HTTP(S) URL to a LaCyTools TXT or TSV summary.
#' @param targets Optional data frame with a unique `target` column, a
#'   `protein` accession and a one-based `protein_site` for each peptide block.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycoproteomicSE()] with absolute intensities.
#' @examples
#' if (file.exists("summary_lacytools.txt")) {
#'   read_lacytools("summary_lacytools.txt")
#' }
#' @export
read_lacytools <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  targets = NULL
) {
  fp <- .read_file_input(fp, c(".txt", ".tsv"))
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  lines <- readr::read_lines(fp)
  keys <- sub("\t.*", "", lines)
  charges <- stringr::str_match(
    keys,
    "^Absolute Intensity \\(Background Subtracted, ([1-9][0-9]*)\\+\\)$"
  )[, 2]
  idx <- which(!is.na(charges))
  if (
    !"LaCyTools Version" %in% keys ||
      !length(idx) ||
      anyDuplicated(charges[idx])
  ) {
    cli::cli_abort(
      "Expected one background-corrected LaCyTools section per charge."
    )
  }
  blocks <- lapply(idx, function(i) {
    mass <- keys[i + 2L]
    if (
      !mass %in%
        c("Monoisotopic Mass", "Exact mass of most abundant isotopologue")
    ) {
      cli::cli_abort("Unknown LaCyTools mass annotation.")
    }
    .intensity_block(lines, i, c("Fraction", mass), TRUE)
  })
  samples <- colnames(blocks[[1]]$values)
  matrices <- lapply(blocks, function(b) {
    if (!setequal(samples, colnames(b$values))) {
      cli::cli_abort("Different samples across LaCyTools charges.")
    }
    b$values[, samples, drop = FALSE]
  })
  values <- do.call(rbind, matrices)
  labels <- unlist(lapply(blocks, function(b) b$labels), use.names = FALSE)
  n <- vapply(blocks, function(b) length(b$labels), integer(1))
  vars <- .lacytools_targets(labels, targets)
  vars$charge <- rep(as.integer(charges[idx]), n)
  vars$variable <- paste0("V", seq_along(labels))
  dimnames(values) <- list(
    vars$variable,
    .reader_samples(samples, sample_name_converter)
  )
  .new_glycoproteomic_se(
    values,
    .process_sample_info(sample_info, colnames(values)),
    vars,
    glycan_type,
    "label-free"
  )
}

.lacytools_targets <- function(labels, targets) {
  parts <- stringr::str_match(
    labels,
    "^(.+?)(H[0-9]+N[0-9]+(?:F[0-9]+)?(?:S[0-9]+)?)$"
  )
  if (anyNA(parts)) {
    cli::cli_abort("Expected LaCyTools peptide block and glycan labels.")
  }
  target <- parts[, 2]
  vars <- tibble::tibble(
    analyte = labels,
    target = target,
    glycan_composition = glyrepr::as_glycan_composition(parts[, 3]),
    protein = target,
    protein_site = NA_integer_
  )
  if (!is.null(targets)) {
    checkmate::assert_data_frame(targets)
    checkmate::assert_names(
      names(targets),
      must.include = c("target", "protein", "protein_site")
    )
    checkmate::assert_character(
      targets$target,
      unique = TRUE,
      any.missing = FALSE,
      min.chars = 1L
    )
    checkmate::assert_character(
      targets$protein,
      any.missing = FALSE,
      min.chars = 1L
    )
    checkmate::assert_integerish(
      targets$protein_site,
      lower = 1L,
      any.missing = FALSE
    )
    index <- match(target, targets$target)
    if (anyNA(index)) {
      cli::cli_abort("No mapping for one or more LaCyTools targets.")
    }
    vars$protein <- targets$protein[index]
    vars$protein_site <- as.integer(targets$protein_site[index])
  }
  vars
}
