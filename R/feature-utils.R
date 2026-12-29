# Convert sample names once, in assay order. Never silently merge two runs.
.reader_samples <- function(samples, converter = NULL) {
  checkmate::assert_character(
    samples,
    any.missing = FALSE,
    unique = TRUE,
    min.chars = 1L,
    min.len = 1L
  )
  if (is.null(converter)) {
    return(samples)
  }
  converted <- converter(samples)
  checkmate::assert_character(
    converted,
    any.missing = FALSE,
    unique = TRUE,
    min.chars = 1L,
    len = length(samples)
  )
  unname(converted)
}

# Build an assay for pre-aligned, already quantified features. Unlike PSM
# aggregation, this preserves explicit zeros and rejects duplicate measurements.
.aligned_features <- function(
  features,
  sample,
  value,
  samples,
  converter = NULL
) {
  if (!nrow(features)) {
    cli::cli_abort("No features remain for import.")
  }
  ids <- dplyr::group_indices(dplyr::group_by(
    features,
    dplyr::across(dplyr::everything())
  ))
  row <- match(ids, unique(ids))
  col <- match(sample, samples)
  if (anyNA(col) || anyDuplicated(data.frame(row, col))) {
    cli::cli_abort("Expected a single measurement per feature and sample.")
  }
  variants <- features[!duplicated(ids), , drop = FALSE]
  variants$variable <- paste0("V", seq_len(nrow(variants)))
  mat <- matrix(
    NA_real_,
    nrow(variants),
    length(samples),
    dimnames = list(variants$variable, .reader_samples(samples, converter))
  )
  mat[cbind(row, col)] <- value
  list(expr_mat = mat, var_info = variants)
}

# Each peak can have several protein mappings. Measure it once, then collect
# the observed accession/site pairs across peaks and samples for each feature.
.aligned_peptide_peaks <- function(rows, samples, keys) {
  mapped <- rows |>
    dplyr::arrange(.data$protein, .data$protein_site, .data$site_annotations) |>
    dplyr::mutate(
      accession = .data$protein,
      protein = dplyr::first(.data$protein),
      protein_site = dplyr::first(.data$protein_site),
      .by = c("sample", "peak")
    )
  keys <- c(keys, "protein", "protein_site")
  annotations <- mapped |>
    dplyr::select(all_of(keys), "accession", "site_annotations") |>
    dplyr::distinct() |>
    dplyr::summarise(
      protein_group = paste(.data$accession, collapse = ";"),
      site_annotations = paste(.data$site_annotations, collapse = ";"),
      .by = all_of(keys)
    )
  peaks <- mapped |>
    dplyr::select(all_of(keys), "sample", "peak", "signal") |>
    dplyr::distinct()
  if (anyDuplicated(peaks[c("sample", "peak")])) {
    cli::cli_abort("Inconsistent assignments or signals for the same peak.")
  }
  values <- peaks |>
    dplyr::summarise(
      value = if (all(is.na(.data$signal))) {
        NA_real_
      } else {
        sum(.data$signal, na.rm = TRUE)
      },
      .by = all_of(c(keys, "sample"))
    )
  out <- .aligned_features(
    values[keys],
    values$sample,
    values$value,
    samples
  )
  out$var_info <- dplyr::left_join(out$var_info, annotations, by = keys)
  out
}
