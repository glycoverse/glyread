#' Read MetaMorpheus glycopeptide identifications
#'
#' Reads `oglyco.psmtsv` (O-Pair) or `nglyco.psmtsv` from a single search.
#' Only target glycopeptide matches meeting the PSM q-value cutoff are
#' included. Samples are the source file basenames, including extensions.
#' Each feature is identified by the modified peptide, protein mapping,
#' composition and localization. Repeated identifications count once per run.
#'
#' O-Pair Level1 and Level1b matches use the reported localized glycans,
#' with one row per localized site. Less certain matches retain the total
#' composition with missing sites. For N searches the site comes from the
#' N-glycosylation marker in the full sequence if unique. Ambiguous protein
#' mappings retain the first accession and all candidates in `protein_group`.
#' The protein position is missing if the start position is ambiguous.
#'
#' @param fp Local path or HTTP(S) URL to the glyco PSM TSV.
#' @param glycan_type Glycan class for this search. Defaults to
#'   `"O-GalNAc"` for O-Pair and `"N"` for N-glycopeptides.
#' @param q_value Maximum inclusive PSM QValue, between 0 and 1.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycoproteomicSE()] with a binary identification
#'   assay. A zero means no passing identification in that sample.
#' @examples
#' if (file.exists("oglyco.psmtsv")) {
#'   read_metamorpheus("oglyco.psmtsv")
#' }
#' @export
read_metamorpheus <- function(
  fp,
  sample_info = NULL,
  glycan_type = NULL,
  sample_name_converter = NULL,
  q_value = 0.01
) {
  fp <- .read_file_input(fp, c(".psmtsv", ".tsv"))
  checkmate::assert_number(q_value, lower = 0, upper = 1)
  df <- .read_metamorpheus_df(fp)
  files <- unique(df[["File Name"]])
  samples <- .reader_samples(
    basename(chartr("\\", "/", files)),
    sample_name_converter
  )
  df$sample <- samples[match(df[["File Name"]], files)]
  df <- df[
    df[["Decoy/Contaminant/Target"]] %in%
      "T" &
      !is.na(df$QValue) &
      df$QValue <= q_value &
      !is.na(df[["Plausible GlycanComposition"]]),
  ]
  if (!nrow(df)) {
    cli::cli_abort("No passing MetaMorpheus glycopeptides.")
  }
  full <- df[["Full Sequence"]]
  n_search <- grepl("\\[N-(linked )?[Gg]lycosylation:", full)
  o_search <- grepl("\\[O-(linked )?[Gg]lycosylation:", full)
  if (all(n_search & !o_search)) {
    if (is.null(glycan_type)) glycan_type <- "N"
  } else if (all(o_search & !n_search)) {
    if (is.null(glycan_type)) glycan_type <- "O-GalNAc"
  } else {
    cli::cli_abort("Expected glycopeptides from a single N or O search.")
  }
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  if (all(n_search) != (glycan_type == "N")) {
    cli::cli_abort("Inconsistent {.arg glycan_type} for this search.")
  }
  tidy <- .tidy_metamorpheus(df, all(n_search))
  .identification_se(tidy, samples, sample_info, glycan_type)
}

.read_metamorpheus_df <- function(fp) {
  # Some versions append a tab to the header only. Non-glyco PSMs can
  # also lack all trailing glycan fields in combined reports.
  fields <- c(
    "File Name",
    "Protein Accession",
    "Base Sequence",
    "Full Sequence",
    "Start and End Residues In Protein",
    "Decoy/Contaminant/Target",
    "QValue",
    "Plausible GlycanComposition",
    "GlycanLocalizationLevel",
    "Localized Glycans with Peptide Site Specific Probability"
  )
  lines <- readr::read_lines(fp, skip_empty_rows = TRUE)
  if (length(lines) < 2) {
    cli::cli_abort("Empty MetaMorpheus report.")
  }
  header <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
  checkmate::assert_names(header, must.include = fields)
  types <- rep("NULL", length(header))
  types[header %in% fields] <- "character"
  types[header == "QValue"] <- "numeric"
  df <- utils::read.delim(
    text = lines[-1],
    header = FALSE,
    col.names = header,
    check.names = FALSE,
    quote = "",
    fill = TRUE,
    colClasses = types,
    na.strings = c("", "NA"),
    row.names = NULL
  )
  checkmate::assert_numeric(df$QValue, lower = 0, upper = 1)
  df
}

.tidy_metamorpheus <- function(df, n_search) {
  full <- df[["Full Sequence"]]
  start <- as.integer(stringr::str_match(
    df[["Start and End Residues In Protein"]],
    "^\\[([0-9]+) to [0-9]+\\]$"
  )[, 2])
  group <- chartr("|", ";", df[["Protein Accession"]])
  checkmate::assert_character(group, any.missing = FALSE, min.chars = 1L)
  data <- tibble::tibble(
    sample = df$sample,
    protein = sub(";.*", "", group),
    protein_group = group,
    peptide = df[["Base Sequence"]],
    modified_peptide = full,
    localization_level = df$GlycanLocalizationLevel,
    glycan_composition = df[["Plausible GlycanComposition"]],
    start = start
  )
  if (n_search) {
    mark <- "\\[N-(linked )?[Gg]lycosylation:"
    before <- sub(paste0(mark, ".*"), "", full)
    peptide_site <- nchar(gsub("\\[[^]]+\\]", "", before))
    peptide_site[
      stringr::str_count(full, mark) != 1 | grepl("|", full, fixed = TRUE)
    ] <- NA_integer_
    data$peptide_site <- peptide_site
  } else {
    loc <- df[["Localized Glycans with Peptide Site Specific Probability"]]
    localized <- data$localization_level %in%
      c("Level1", "Level1b") &
      !is.na(loc)
    pattern <- "\\[([0-9]+),([A-Za-z0-9]+),[0-9.]+\\]"
    if (
      any(!grepl(paste0("^(?:", pattern, ")+$"), loc[localized], perl = TRUE))
    ) {
      cli::cli_abort("Invalid O-Pair localization.")
    }
    matches <- stringr::str_match_all(ifelse(localized, loc, ""), pattern)
    sizes <- vapply(matches, nrow, integer(1))
    data <- data[rep(seq_len(nrow(data)), pmax(1L, sizes)), ]
    data$peptide_site <- NA_integer_
    if (any(localized)) {
      sites <- do.call(rbind, matches)
      idx <- rep(localized, pmax(1L, sizes))
      data$peptide_site[idx] <- as.integer(sites[, 2])
      data$glycan_composition[idx] <- sites[, 3]
    }
  }
  if (
    any(
      data$peptide_site < 1L | data$peptide_site > nchar(data$peptide),
      na.rm = TRUE
    )
  ) {
    cli::cli_abort("MetaMorpheus peptide site out of range.")
  }
  data$protein_site <- data$start + data$peptide_site - 1L
  data$start <- NULL
  if (any(!grepl("^([HNAFG][0-9]+)+$", data$glycan_composition))) {
    cli::cli_abort("Unsupported MetaMorpheus composition.")
  }
  data
}

.identification_se <- function(tidy, samples, sample_info, glycan_type) {
  hits <- dplyr::distinct(tidy)
  out <- .aligned_features(
    dplyr::select(hits, -"sample"),
    hits$sample,
    rep(1, nrow(hits)),
    samples
  )
  out$expr_mat[is.na(out$expr_mat)] <- 0
  v <- out$var_info
  v$glycan_composition <- glyrepr::as_glycan_composition(v$glycan_composition)
  .new_glycoproteomic_se(
    out$expr_mat,
    .process_sample_info(sample_info, samples),
    v,
    glycan_type,
    "identification"
  )
}
