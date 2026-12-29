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
