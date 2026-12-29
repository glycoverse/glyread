#' Read GRable site-specific N-glycopeptide results
#'
#' Imports the `Selection Results` sheet of GRable 1.0 workbooks, one per
#' sample. Uses the first `intensity` column (monoisotopic peak) and the
#' full glycan counts before `Hex[-core]`. A missing NeuAc column in a
#' three-residue search implies a count of zero.
#'
#' Unmatched rows are skipped. A peak assigned to different peptides,
#' modifications, peptide sites or compositions is excluded with a message.
#' Shared protein assignments for the same modified peptide and glycan are
#' counted once. All accessions and corresponding GRable site annotations
#' are retained in `protein_group` and `site_annotations`. The first accession
#' in sorted order is used for `protein`. A multi-site match retains its
#' combined composition, with the individual site coordinates set to `NA`.
#' Intensities are summed across distinct peaks of the same feature.
#'
#' @param fp One or more paths or HTTP(S) URLs to GRable XLSX workbooks.
#'   Names identify samples. By default, use file basenames without
#'   `_Output-file_GRable.xlsx` or `.xlsx`.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycoproteomicSE()] of N-glycopeptide peak intensities.
#' @examples
#' if (file.exists("hAGP_Output-file_GRable.xlsx")) {
#'   read_grable("hAGP_Output-file_GRable.xlsx")
#' }
#' @export
read_grable <- function(fp, sample_info = NULL, sample_name_converter = NULL) {
  checkmate::assert_character(
    fp,
    min.chars = 1L,
    min.len = 1L,
    any.missing = FALSE
  )
  .validate_read_args(
    sample_info,
    sample_name_converter = sample_name_converter
  )
  samples <- names(fp)
  if (is.null(samples)) {
    samples <- utils::URLdecode(basename(sub("[?#].*$", "", fp)))
    samples <- sub(
      "(_Output-file_GRable)?[.]xlsx$",
      "",
      samples,
      ignore.case = TRUE
    )
  }
  samples <- .reader_samples(samples, sample_name_converter)
  rows <- lapply(seq_along(fp), function(i) {
    df <- .read_grable_df(fp[[i]])
    selected <- .grable_peaks(df, samples[i])
    selected$sample <- rep(samples[i], nrow(selected))
    selected
  }) |>
    dplyr::bind_rows() |>
    dplyr::group_by(dplyr::across(-c("peak", "intensity"))) |>
    dplyr::summarise(value = sum(.data$intensity), .groups = "drop")
  out <- .aligned_features(
    dplyr::select(rows, -"sample", -"value"),
    rows$sample,
    rows$value,
    samples
  )
  vars <- out$var_info
  vars$glycan_composition <- .convert_pglyco3_comp(vars$glycan_composition)
  .new_glycoproteomic_se(
    out$expr_mat,
    .process_sample_info(sample_info, samples),
    vars,
    "N",
    "label-free"
  )
}

.read_grable_df <- function(fp) {
  fp <- .read_file_input(fp, ".xlsx")
  if (.is_http_url(fp)) {
    path <- tempfile(fileext = ".xlsx")
    on.exit(unlink(path), add = TRUE)
    curl::curl_download(fp, path, quiet = TRUE)
    fp <- path
  }
  data <- readxl::read_xlsx(
    fp,
    sheet = "Selection Results",
    col_names = FALSE,
    col_types = "text",
    .name_repair = "unique_quiet"
  )
  if (nrow(data) < 2L) {
    cli::cli_abort("Empty GRable selection report.")
  }
  header <- unlist(data[1, ], use.names = FALSE)
  .tidy_grable(data[-1, ], header)
}

.tidy_grable <- function(data, header) {
  # Two intensity columns refer to different experiments, and residue
  # names reappear in the part of the table with the glycan core removed.
  fields <- c(
    "peak_no",
    "rt",
    "intensity",
    "M(gpep, obs)",
    "prot_acc",
    "pep_start",
    "pep_end",
    "pep_seq",
    "pep_var_mod_pos",
    "Siteseqpos",
    "Nigot",
    "rank",
    "Hex",
    "HexNAc",
    "dHex"
  )
  cols <- c(3L, 7:9, 12L, 14:19, 25:28)
  if (
    !identical(header[cols], fields) ||
      !header[29] %in% c("NeuAc", "Hex[-core]") ||
      (header[29] == "NeuAc" && !header[30] %in% "Hex[-core]")
  ) {
    cli::cli_abort("Unexpected GRable selection columns.")
  }
  counts <- if (header[29] == "NeuAc") 26:29 else 26:28
  matched <- rowSums(!is.na(data[counts]))
  if (any(matched > 0 & matched != length(counts))) {
    cli::cli_abort("Incomplete GRable composition.")
  }
  data <- data[matched > 0, ]
  if (!nrow(data)) {
    cli::cli_abort("No matched GRable glycans.")
  }
  number <- function(i) {
    x <- suppressWarnings(as.numeric(data[[i]]))
    checkmate::assert_numeric(x, finite = TRUE, lower = 0, any.missing = FALSE)
    x
  }
  integer_col <- function(i) {
    x <- number(i)
    checkmate::assert_integerish(x)
    as.integer(x)
  }
  n <- integer_col(19)
  start <- integer_col(14)
  peptide <- data[[16]]
  annotations <- data[[18]]
  if (
    anyNA(data[c(3, 12, 16:18)]) ||
      any(start < 1L | integer_col(15) - start + 1L != nchar(peptide)) ||
      any(n < 1L | stringr::str_count(annotations, "[0-9]+\\(") != n)
  ) {
    cli::cli_abort("Invalid GRable peptide or site annotation.")
  }
  position <- as.integer(stringr::str_match(annotations, "^([0-9]+)\\(")[, 2])
  position[n != 1L] <- NA_integer_
  site <- position - start + 1L
  if (
    any(
      n == 1L &
        (is.na(site) |
          site < 1L |
          site > nchar(peptide) |
          substr(peptide, site, site) != "N")
    )
  ) {
    cli::cli_abort("Inconsistent GRable glycosite.")
  }
  neuac <- if (length(counts) == 4L) integer_col(29) else rep(0L, nrow(data))
  comp <- paste0(
    "H(",
    integer_col(26),
    ")N(",
    integer_col(27),
    ")F(",
    integer_col(28),
    ")A(",
    neuac,
    ")"
  )
  tibble::tibble(
    peak = data[[3]],
    intensity = number(8),
    protein = data[[12]],
    peptide = peptide,
    modifications = data[[17]],
    peptide_site = site,
    protein_site = position,
    site_annotations = annotations,
    glycan_composition = comp
  )
}

.grable_peaks <- function(df, sample) {
  candidates <- dplyr::distinct(dplyr::select(
    df,
    -"protein",
    -"protein_site",
    -"site_annotations"
  ))
  ambiguous <- unique(candidates$peak[duplicated(candidates$peak)])
  if (length(ambiguous)) {
    cli::cli_inform(
      "Excluded {length(ambiguous)} ambiguous GRable peak{?s} in {.val {sample}}."
    )
    df <- df[!df$peak %in% ambiguous, ]
  }
  df |>
    dplyr::distinct() |>
    dplyr::arrange(.data$protein, .data$site_annotations) |>
    dplyr::group_by(dplyr::across(
      -c("protein", "protein_site", "site_annotations")
    )) |>
    dplyr::summarise(
      protein_group = paste(.data$protein, collapse = ";"),
      site_annotations = paste(.data$site_annotations, collapse = ";"),
      protein = dplyr::first(.data$protein),
      protein_site = dplyr::first(.data$protein_site),
      .groups = "drop"
    )
}
