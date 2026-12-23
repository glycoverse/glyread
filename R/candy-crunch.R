#' Read CandyCrunch glycomics results
#'
#' Import a single-run prediction table or a batch feature table from
#' [CandyCrunch](https://github.com/BojarLab/CandyCrunch). Each reported peak
#' or isomer group keeps its own row, even when predictions are identical.
#'
#' @details
#' Use the CSV or XLSX result table written by CandyCrunch's `--output`
#' option or downloaded from the browser. The separate batch report
#' (`--report`), its internal-standard measurements and the MIRAGE workbook
#' (`--mirage`) are outside the scope of this reader.
#'
#' For several runs, use the combined feature table from `wrap_inference_batch`.
#' Each sample is paired with its `evidence_<sample>` column by name. Evidence
#' fields in `rowData` keep the original sample names, including spaces and
#' punctuation, even when `sample_name_converter` renames the assay columns.
#' For example, the sample `evidence_ctrl` has the field `evidence_evidence_ctrl`.
#' Older tables containing only `top1_pred` and sample columns are also supported.
#'
#' Batch values are imported as exported. CandyCrunch 1.0.6 reports spectrum
#' counts when all runs lack intensities. In a mixed batch it expresses counts
#' as percentages for runs without intensities. Check the input runs before
#' comparing these percentages with intensity-based relative abundances.
#'
#' For a single run, the reader uses `rel_abundance`, falling back to
#' `abundance` or, with a warning, `num_spectra` when intensities are absent.
#' The sample name comes from `condition_label` if present, otherwise from
#' the result file name without its extension. Sample identifiers in
#' `sample_info` must match the names after any conversion. For labels with
#' leading zeros, prefer CSV because the browser's Excel export can convert
#' `condition_label` to a number.
#'
#' The reader accepts dictionary, residue-name and letter forms of
#' `composition`. In CandyCrunch shorthand, `A` denotes Neu5Ac and `S` denotes
#' sulfate. Missing compositions are derived from the top prediction when
#' possible. The original labels retain linkage-specific information.
#'
#' @inheritParams read_pglyco3
#' @param fp Local path or HTTP(S) URL of a CandyCrunch CSV or XLSX result table.
#' @param glycan_type Glycan type. Use `"N"` (default), `"O"`, `"O-GalNAc"`,
#'   `"O-GlcNAc"`, `"O-Man"`, `"O-Fuc"`, `"O-Glc"`, `"HMO"` or `"GSL"`.
#' @param parse_structure Include `top1_pred` as a parsed `glycan_structure`
#'   column (default `TRUE`). When `FALSE`, predictions are parsed only where
#'   needed to obtain missing compositions.
#'
#' @returns A [glyexp::GlycomicSE()] with the reported abundances, including
#'   zeros and missing values. `rowData` includes `glycan_composition`,
#'   optionally `glycan_structure`, and the reported annotations, including
#'   `mz`, `rt`, `charge` and `glytoucan_id` when available. A missing or
#'   unparseable prediction gives an `NA` structure.
#' @examples
#' fp <- tempfile(fileext = ".csv")
#' writeLines(c(
#'   "top1_pred,composition,run1,run2,evidence_run1,evidence_run2",
#'   "Gal(b1-3)GalNAc,H1N1,15.2,21.3,ms2,ms2",
#'   "Neu5Ac(a2-3)Gal(b1-3)GalNAc,H1N1A1,84.8,78.7,ms2,ms1_only"
#' ), fp)
#' se <- read_candy_crunch(fp, glycan_type = "O-GalNAc")
#' SummarizedExperiment::rowData(se)[[paste0("evidence_", colnames(se)[1])]]
#' unlink(fp)
#' @export
read_candy_crunch <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL,
  parse_structure = TRUE
) {
  checkmate::assert_string(fp)
  fp <- .read_file_input(fp, c(".csv", ".xlsx"))
  .validate_read_args(
    sample_info = sample_info,
    glycan_type = glycan_type,
    extra_glycan_types = c("O", "HMO", "GSL"),
    sample_name_converter = sample_name_converter
  )
  checkmate::assert_flag(parse_structure)

  filename <- if (.is_http_url(fp)) {
    utils::URLdecode(basename(sub("[?#].*$", "", fp)))
  } else {
    basename(fp)
  }
  df <- .read_candy_crunch_df(fp, filename)
  result <- .tidy_candy_crunch(df, fs::path_ext_remove(filename))
  abundance <- result$abundance
  samples <- colnames(abundance)
  if (!is.null(sample_name_converter)) {
    samples <- sample_name_converter(samples)
    checkmate::assert_character(
      samples,
      len = ncol(abundance),
      min.chars = 1,
      any.missing = FALSE,
      unique = TRUE
    )
    colnames(abundance) <- samples
  }
  sample_info <- .process_sample_info(sample_info, samples)
  var_info <- .candy_crunch_annotations(result$annotations, parse_structure)
  rownames(abundance) <- var_info$variable
  .new_glycomic_se(
    abundance, sample_info, var_info, glycan_type,
    check_row_data_names = FALSE
  )
}

.read_candy_crunch_df <- function(fp, filename) {
  # Read labels as text to preserve numeric-looking run identifiers.
  na <- c("", "NA", "NaN", "nan", "None")
  if (grepl("[.]xlsx$", filename, ignore.case = TRUE)) {
    if (.is_http_url(fp)) {
      workbook <- tempfile(fileext = ".xlsx")
      on.exit(unlink(workbook), add = TRUE)
      curl::curl_download(fp, workbook, quiet = TRUE)
      fp <- workbook
    }
    df <- readxl::read_xlsx(
      fp,
      col_types = "text",
      na = na,
      .name_repair = "minimal"
    )
  } else {
    df <- readr::read_csv(
      fp,
      col_types = readr::cols(.default = "c"),
      na = na,
      name_repair = "minimal"
    )
    readr::stop_for_problems(df)
  }
  # pandas can export an unnamed row index before the feature columns.
  if (ncol(df) && names(df)[1] == "") {
    df <- df[-1]
  }
  checkmate::assert_names(names(df), type = "unique")
  if (!any(c("top1_pred", "composition") %in% names(df))) {
    cli::cli_abort(
      "Expected a CandyCrunch {.field top1_pred} or {.field composition} column."
    )
  }
  if (!nrow(df)) {
    cli::cli_abort("The CandyCrunch table contains no features.")
  }
  df
}

.candy_crunch_evidence <- function(headers) {
  evidence <- grep("^evidence_", headers, value = TRUE)
  # A run named evidence_ctrl has evidence_evidence_ctrl as its partner.
  # Resolve the longest prefixes first so a column can only fill one role.
  nested <- grep("^evidence_evidence_", evidence, value = TRUE)
  for (field in nested[order(nchar(nested), decreasing = TRUE)]) {
    if (field %in% evidence) {
      evidence <- setdiff(evidence, sub("^evidence_", "", field))
    }
  }
  evidence
}

.tidy_candy_crunch <- function(df, filename) {
  headers <- names(df)
  evidence <- .candy_crunch_evidence(headers)
  measures <- intersect(c("rel_abundance", "abundance", "num_spectra"), headers)
  numeric_fields <- c(
    "m/z",
    "RT",
    "charge",
    "n_files_ms2",
    "confidence",
    "annotation_score",
    "ppm_error",
    measures
  )
  if (length(measures) && !length(evidence)) {
    values <- measures[1]
    if (values == "num_spectra") {
      cli::cli_warn(
        "No intensities found. Using {.field num_spectra} as abundance."
      )
    }
    labels <- df[["condition_label"]]
    labels <- unique(labels[!is.na(labels)])
    if (length(labels) > 1L) {
      cli::cli_abort(
        "Use the CandyCrunch batch feature table for multiple runs."
      )
    }
    samples <- if (length(labels)) labels else filename
  } else {
    annotations <- c(
      numeric_fields,
      "top1_pred",
      "composition",
      "GlyTouCan_ID",
      "flag",
      "reducing_end",
      "references",
      "formula",
      "curation",
      "predictions",
      "evidence",
      "notes",
      "condition_label",
      "SNFG"
    )
    # Earlier batch tables have no per-run evidence columns. When present,
    # match by name so reordering the evidence cannot reorder the assay.
    samples <- setdiff(headers, c(annotations, evidence))
    if (length(evidence)) {
      runs <- sub("^evidence_", "", evidence)
      checkmate::assert_names(headers, must.include = runs)
      unpaired <- setdiff(samples, runs)
      if (length(unpaired)) {
        cli::cli_abort(
          "Missing CandyCrunch evidence columns for {.field {unpaired}}."
        )
      }
      samples <- intersect(headers, runs)
    }
    values <- samples
  }
  if (!length(values)) {
    cli::cli_abort("Expected at least one CandyCrunch abundance column.")
  }
  for (field in union(values, intersect(headers, numeric_fields))) {
    x <- df[[field]]
    number <- suppressWarnings(as.numeric(x))
    if (any(!is.na(x) & !is.finite(number))) {
      cli::cli_abort(
        "Expected numeric values in CandyCrunch column {.field {field}}."
      )
    }
    df[[field]] <- number
  }
  abundance <- as.matrix(df[values])
  colnames(abundance) <- samples
  list(abundance = abundance, annotations = df[setdiff(headers, values)])
}

.candy_crunch_annotations <- function(df, parse_structure) {
  df <- dplyr::rename(
    df,
    any_of(c(mz = "m/z", rt = "RT", glytoucan_id = "GlyTouCan_ID"))
  )
  df$variable <- paste0("G", seq_len(nrow(df)))
  if (!"composition" %in% names(df)) {
    df$composition <- NA_character_
  }
  composition <- df$composition
  composition[composition == "{}"] <- NA_character_
  df$glycan_composition <- .parse_candy_crunch_comp(composition)
  missing <- is.na(composition)
  if (parse_structure || any(missing)) {
    if (!"top1_pred" %in% names(df)) {
      df$top1_pred <- NA_character_
    }
    pred <- df$top1_pred
    if (!parse_structure) {
      pred[!missing] <- NA_character_
    }
    structure <- glyparse::parse_iupac_condensed(pred, on_failure = "na")
    failed <- which(!is.na(pred) & is.na(structure))
    if (length(failed)) {
      cli::cli_warn(
        "Could not parse CandyCrunch {.field top1_pred} in row{?s} {failed}."
      )
    }
    if (any(missing)) {
      df$glycan_composition[missing] <- structure[missing] |>
        glyrepr::as_glycan_composition() |>
        glyrepr::convert_to_generic()
    }
    if (parse_structure) {
      df$glycan_structure <- structure
    }
  }
  df
}

.parse_candy_crunch_comp <- function(x) {
  # CandyCrunch uses S for sulfate. Map its letters before calling glyrepr,
  # whose own shorthand uses S for NeuAc.
  codes <- c(
    H = "Hex",
    N = "HexNAc",
    F = "dHex",
    A = "NeuAc",
    G = "NeuGc",
    E = "NeuAc",
    L = "NeuAc",
    Ge = "NeuGc",
    Gl = "NeuGc",
    KdnE = "Kdn",
    KdnL = "Kdn"
  )
  counts <- lapply(x, \(label) {
    if (is.na(label)) {
      return(NULL)
    }
    if (startsWith(label, "{")) {
      pair <- "['\"]([A-Za-z0-9_-]+)['\"]\\s*:\\s*([0-9]+)"
      valid <- paste0("^\\{\\s*", pair, "(?:\\s*,\\s*", pair, ")*\\s*\\}$")
    } else {
      pair <- "(Neu5[AG]c|[A-Za-z]+)([0-9]+)"
      valid <- paste0("^(?:", pair, ")+$")
    }
    if (!grepl(valid, label, perl = TRUE)) {
      cli::cli_abort("Invalid CandyCrunch composition {.val {label}}.")
    }
    parts <- stringr::str_match_all(label, pair)[[1]]
    residues <- sub("_a2-[36]$", "", parts[, 2])
    short <- residues %in% names(codes)
    residues[short] <- codes[residues[short]]
    stats::setNames(as.integer(parts[, 3]), residues)
  })
  glyrepr::convert_to_generic(glyrepr::as_glycan_composition(counts))
}
