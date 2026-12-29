#' Read GPQuest 2 glycopeptide results
#'
#' Imports CSV search results, excluding decoys, non-normal matches,
#' and records without the requested glycan assignment. Uses the selected
#' `NGLYCAN` or `OGLYCAN` composition before the adduct suffix. The plural
#' columns list alternatives and are not counted as extra identifications.
#' A spectrum may have candidates in both searches. Select one class per
#' import. GPQuest does not report site coordinates here, so they are
#' recorded as missing.
#'
#' @param fp Character vector of paths or HTTP(S) URLs to GPQuest CSV files.
#'   For identification, each file is a sample named from the vector names
#'   or file basenames without the extension. For TMT supply a single file.
#' @param quant_method Use `"identification"` for binary detections per run or
#'   `"TMT"` for summed channel intensities from the `Reporters` field.
#' @param fdr Maximum inclusive reported FDR as a fraction.
#' @param glycan_type Use `"N"` for NGLYCAN and an O-glycan class such as
#'   `"O-GalNAc"` for OGLYCAN.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycoproteomicSE()] with one row per modified
#'   peptide, protein group and glycan composition.
#' @examples
#' if (file.exists("run1.csv")) {
#'   read_gpquest("run1.csv")
#' }
#' @export
read_gpquest <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  quant_method = c("identification", "TMT"),
  fdr = 0.01
) {
  checkmate::assert_character(
    fp,
    min.len = 1L,
    any.missing = FALSE,
    min.chars = 1L
  )
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  quant_method <- rlang::arg_match(quant_method)
  checkmate::assert_number(fdr, lower = 0, upper = 1)
  if (quant_method == "TMT") {
    checkmate::assert_string(fp)
    data <- .gpquest_hits(fp[[1]], glycan_type, fdr)
    return(.gpquest_tmt(data, sample_info, glycan_type, sample_name_converter))
  }
  samples <- names(fp)
  if (is.null(samples)) {
    samples <- sub(
      "[.]csv$",
      "",
      utils::URLdecode(basename(sub("[?#].*$", "", fp))),
      ignore.case = TRUE
    )
  }
  samples <- .reader_samples(samples, sample_name_converter)
  data <- lapply(seq_along(fp), function(i) {
    hits <- .gpquest_hits(fp[[i]], glycan_type, fdr)
    hits$reporters <- NULL
    hits$sample <- rep(samples[i], nrow(hits))
    hits
  }) |>
    dplyr::bind_rows()
  .identification_se(data, samples, sample_info, glycan_type)
}

.gpquest_hits <- function(fp, glycan_type, fdr) {
  types <- readr::cols_only(
    MS2 = "c",
    `Protein Accession` = "c",
    Sequence = "c",
    Peptide = "c",
    NGLYCAN = "c",
    OGLYCAN = "c",
    Status = "c",
    FDR = "d",
    Reporters = "c"
  )
  df <- readr::read_csv(
    .read_file_input(fp, ".csv"),
    col_types = types,
    progress = FALSE,
    name_repair = "check_unique"
  )
  readr::stop_for_problems(df)
  checkmate::assert_names(names(df), must.include = names(types$cols))
  checkmate::assert_numeric(df$FDR, lower = 0, upper = 1)
  accession <- sub(";+$", "", df[["Protein Accession"]])
  glycan <- if (glycan_type == "N") df$NGLYCAN else df$OGLYCAN
  keep <- df$Status %in%
    "NORMAL" &
    !is.na(accession) &
    !grepl("(^|;)DECOY($|;|_)", accession) &
    !is.na(df$FDR) &
    df$FDR <= fdr &
    !is.na(glycan)
  df <- df[keep, ]
  checkmate::assert_character(df$MS2, any.missing = FALSE, unique = TRUE)
  group <- accession[keep]
  composition <- sub(":.*", "", glycan[keep])
  if (any(!grepl("^N[0-9]+H[0-9]+F[0-9]+S[0-9]+G[0-9]+$", composition))) {
    cli::cli_abort("Unsupported GPQuest glycan composition.")
  }
  composition <- gsub("[NHFSG]0(?=[A-Z]|$)", "", composition, perl = TRUE)
  checkmate::assert_character(composition, min.chars = 1L)
  tibble::tibble(
    peptide = df$Sequence,
    modified_peptide = df$Peptide,
    protein = sub(";.*", "", group),
    protein_group = group,
    peptide_site = rep(NA_integer_, nrow(df)),
    protein_site = rep(NA_integer_, nrow(df)),
    glycan_composition = composition,
    reporters = df$Reporters
  )
}

.gpquest_tmt <- function(data, sample_info, glycan_type, converter) {
  if (!nrow(data) || anyNA(data$reporters)) {
    cli::cli_abort("No passing GPQuest matches with complete TMT reporters.")
  }
  pairs <- strsplit(data$reporters, ";", fixed = TRUE)
  channels <- sub("/.*", "", pairs[[1]])
  if (
    length(channels) < 2L || any(!grepl("^[0-9]+[NC]?/[^/]+$", unlist(pairs)))
  ) {
    cli::cli_abort("Invalid GPQuest reporter values.")
  }
  .reader_samples(channels)
  if (
    !all(vapply(
      pairs,
      function(row) {
        setequal(sub("/.*", "", row), channels) &&
          length(row) == length(channels)
      },
      logical(1)
    ))
  ) {
    cli::cli_abort("Inconsistent GPQuest reporter channels.")
  }
  values <- t(vapply(
    pairs,
    function(row) {
      row <- row[match(channels, sub("/.*", "", row))]
      suppressWarnings(as.numeric(sub("^[^/]+/", "", row)))
    },
    numeric(length(channels))
  ))
  checkmate::assert_numeric(
    as.vector(values),
    any.missing = FALSE,
    finite = TRUE,
    lower = 0
  )
  data$reporters <- NULL
  ids <- dplyr::group_indices(dplyr::group_by(
    data,
    dplyr::across(dplyr::everything())
  ))
  vars <- data[!duplicated(ids), ]
  vars$variable <- paste0("V", seq_len(nrow(vars)))
  vars$glycan_composition <- glyrepr::as_glycan_composition(
    vars$glycan_composition
  )
  mat <- rowsum(values, ids, reorder = FALSE)
  dimnames(mat) <- list(vars$variable, .reader_samples(channels, converter))
  .new_glycoproteomic_se(
    mat,
    .process_sample_info(sample_info, colnames(mat)),
    vars,
    glycan_type,
    "TMT"
  )
}
