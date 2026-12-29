#' Read GlycReSoft glycan or N-glycopeptide LC-MS results
#'
#' Import one GlycReSoft chromatogram CSV per sample. Supply either
#' glycan LC-MS results or N-glycopeptide LC-MS/MS results, not the
#' separate spectrum match exports. The assay sums `total_signal` for
#' each composition or modified glycopeptide and protein mapping.
#'
#' For glycan runs, unidentified chromatograms, ambiguous assignments
#' and chromatograms used as mass shifts of other peaks are excluded.
#' For glycopeptide runs, each `group_id` contributes at most once. Shared
#' protein mappings are retained in `protein_group` and `protein_sites`.
#' The first accession and its site are used for `protein` and `protein_site`.
#' Groups with conflicting passing glycopeptide assignments are omitted.
#' A zero without a chromatographic start time denotes an identification
#' without a measured signal and is imported as missing.
#'
#' Protein positions use the zero-based `peptide_start` and the
#' `N-Glycosylation` marker. The `n_glycosylation_sites` column can
#' include other potential sites and is not used for localization.
#'
#' @param fp Character vector of paths or HTTP(S) URLs to CSV reports.
#'   Names identify samples. Otherwise, sample names come from the analysis
#'   before ` @@ ` for peptides, or file basenames without `.csv` for glycans.
#' @param q_value Maximum inclusive `q_value` for glycopeptide results only.
#' @param glycan_type Glycan class. Glycopeptide imports require `"N"`.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycomicSE()] for glycan data or a
#'   [glyexp::GlycoproteomicSE()] for N-glycopeptides.
#' @examples
#' if (file.exists("sample.glycopeptides.csv")) {
#'   read_glycresoft("sample.glycopeptides.csv")
#' }
#' @export
read_glycresoft <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  q_value = 0.01
) {
  checkmate::assert_character(
    fp,
    min.len = 1L,
    min.chars = 1L,
    any.missing = FALSE
  )
  checkmate::assert_number(q_value, lower = 0, upper = 1)
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  tables <- lapply(unname(fp), .read_glycresoft_df)
  peptide <- vapply(
    tables,
    function(d) "glycopeptide" %in% names(d),
    logical(1)
  )
  if (any(peptide) && !all(peptide)) {
    cli::cli_abort("Cannot mix glycan and glycopeptide reports.")
  }
  if (any(peptide) && glycan_type != "N") {
    cli::cli_abort("Expected N-glycopeptide data.")
  }
  samples <- names(fp)
  if (is.null(samples)) {
    samples <- if (all(peptide)) {
      vapply(tables, function(d) sub(" @ .*", "", d$analysis[1]), character(1))
    } else {
      sub(
        "[.]csv$",
        "",
        utils::URLdecode(basename(sub("[?#].*$", "", fp))),
        ignore.case = TRUE
      )
    }
  }
  samples <- .reader_samples(samples, sample_name_converter)
  rows <- lapply(seq_along(tables), function(i) {
    df <- tables[[i]]
    x <- if (all(peptide)) {
      .glycresoft_peptides(df, q_value)
    } else {
      .glycresoft_glycans(df)
    }
    x$sample <- rep(samples[i], nrow(x))
    x
  }) |>
    dplyr::bind_rows() |>
    dplyr::group_by(dplyr::across(-"signal")) |>
    dplyr::summarise(
      value = if (all(is.na(.data$signal))) {
        NA_real_
      } else {
        sum(.data$signal, na.rm = TRUE)
      },
      .groups = "drop"
    )
  out <- .aligned_features(
    dplyr::select(rows, -"sample", -"value"),
    rows$sample,
    rows$value,
    samples
  )
  vars <- out$var_info
  vars$glycan_composition <- glyrepr::as_glycan_composition(
    vars$glycan_composition
  )
  info <- .process_sample_info(sample_info, samples)
  if (all(peptide)) {
    return(.new_glycoproteomic_se(out$expr_mat, info, vars, "N", "label-free"))
  }
  .new_glycomic_se(out$expr_mat, info, vars, glycan_type)
}

.read_glycresoft_df <- function(fp) {
  types <- readr::cols(.default = "c", total_signal = "d")
  df <- readr::read_csv(
    .read_file_input(fp, ".csv"),
    col_types = types,
    name_repair = "check_unique",
    progress = FALSE
  )
  readr::stop_for_problems(df)
  checkmate::assert_names(
    names(df),
    must.include = c(
      "total_signal",
      "start_time",
      "charge_states",
      "mass_shifts"
    )
  )
  checkmate::assert_numeric(
    df$total_signal,
    lower = 0,
    finite = TRUE,
    any.missing = FALSE,
    min.len = 1L
  )
  if ("glycopeptide" %in% names(df)) {
    fields <- c(
      "group_id",
      "peptide_start",
      "peptide_end",
      "protein_name",
      "analysis",
      "q_value",
      "glycopeptide"
    )
    checkmate::assert_names(names(df), must.include = fields)
    checkmate::assert_false(anyNA(df[fields]))
    if (length(unique(df$analysis)) != 1L) {
      cli::cli_abort("Expected one GlycReSoft analysis per file.")
    }
  } else {
    checkmate::assert_names(
      names(df),
      must.include = c("composition", "ambiguous_with", "used_as_mass_shift")
    )
  }
  df
}

.glycresoft_glycans <- function(df) {
  keep <- !is.na(df$composition) &
    df$composition != "None" &
    is.na(df$ambiguous_with) &
    is.na(df$used_as_mass_shift)
  tibble::tibble(
    glycan_composition = .glycresoft_composition(df$composition[keep]),
    signal = df$total_signal[keep]
  )
}

.glycresoft_composition <- function(x) {
  keys <- c(Hex = "H", HexNAc = "N", Fuc = "F", Neu5Ac = "A", Neu5Gc = "G")
  unique_x <- unique(x)
  tokens <- stringr::str_match_all(unique_x, "([A-Za-z0-9]+):([1-9][0-9]*)")
  parsed <- vapply(
    seq_along(tokens),
    function(i) {
      m <- tokens[[i]]
      if (
        !nrow(m) ||
          any(!m[, 2] %in% names(keys)) ||
          anyDuplicated(m[, 2]) ||
          paste0("{", paste(m[, 1], collapse = "; "), "}") != unique_x[i]
      ) {
        cli::cli_abort("Unsupported GlycReSoft composition.")
      }
      idx <- order(match(m[, 2], names(keys)))
      paste0(keys[m[idx, 2]], m[idx, 3], collapse = "")
    },
    character(1)
  )
  parsed[match(x, unique_x)]
}

.glycresoft_peptides <- function(df, cutoff) {
  q <- suppressWarnings(as.numeric(df$q_value))
  checkmate::assert_numeric(q, lower = 0, upper = 1, any.missing = FALSE)
  df <- df[q <= cutoff, ]
  distinct <- dplyr::distinct(df, .data$group_id, .data$glycopeptide)
  conflicts <- unique(distinct$group_id[duplicated(distinct$group_id)])
  if (length(conflicts)) {
    cli::cli_inform(
      "Excluded {length(conflicts)} ambiguous GlycReSoft group{?s}."
    )
    df <- df[!df$group_id %in% conflicts, ]
  }
  seq <- sub("\\{.*$", "", df$glycopeptide)
  marker <- "\\(N-Glycosylation\\)"
  if (any(stringr::str_count(seq, marker) != 1L)) {
    cli::cli_abort("Expected a single GlycReSoft N-glycosylation marker.")
  }
  peptide <- gsub("\\([^()]*\\)", "", seq)
  site <- nchar(gsub("\\([^()]*\\)", "", sub(paste0(marker, ".*"), "", seq)))
  start <- suppressWarnings(as.numeric(df$peptide_start))
  end <- suppressWarnings(as.numeric(df$peptide_end))
  checkmate::assert_integerish(start, lower = 0L, any.missing = FALSE)
  if (
    anyNA(end) ||
      any(end - start != nchar(peptide) | substr(peptide, site, site) != "N")
  ) {
    cli::cli_abort("Inconsistent GlycReSoft peptide interval or site.")
  }
  group <- sub("^(sp|tr)\\|([^|]+)\\|.*", "\\2", df$protein_name)
  signal <- df$total_signal
  signal[signal == 0 & is.na(df$start_time)] <- NA_real_
  comp <- .glycresoft_composition(sub("^[^{]+", "", df$glycopeptide))
  data <- tibble::tibble(
    id = df$group_id,
    peptide = peptide,
    modified_peptide = seq,
    peptide_site = site,
    protein = group,
    protein_site = as.integer(start) + site,
    glycan_composition = comp,
    signal = signal
  ) |>
    dplyr::distinct() |>
    dplyr::arrange(.data$protein, .data$protein_site) |>
    dplyr::group_by(dplyr::across(-c("protein", "protein_site"))) |>
    dplyr::summarise(
      protein_group = paste(.data$protein, collapse = ";"),
      protein_sites = paste(.data$protein_site, collapse = ";"),
      protein = dplyr::first(.data$protein),
      protein_site = dplyr::first(.data$protein_site),
      .groups = "drop"
    )
  if (anyDuplicated(data$id)) {
    cli::cli_abort("Inconsistent GlycReSoft group signals.")
  }
  data$id <- NULL
  data
}
