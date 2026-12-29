#' Read Protein Prospector glycopeptide search results
#'
#' Import a tab-delimited glycopeptide report with one selected match per
#' spectrum. Apply any desired score and false discovery rate filters before
#' export. Each `Fraction` is treated as a separate sample. The assay sums
#' reported precursor `Intensity` across spectra and charge states with the
#' same peptide, modifications, glycan and protein mapping. These are
#' scan-level intensities, not integrated chromatographic areas.
#'
#' A single glycan must be marked with `*` before the site separator in
#' `Mods`. Missing and ambiguous localizations retain the original modification
#' string with missing site coordinates. Shared peptides use the first
#' accession and its matching start, retaining all accessions and starts
#' in `protein_group` and `protein_starts`.
#'
#' @param fp Local path or HTTP(S) URL to the tab-separated TXT or TSV file.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycoproteomicSE()] with summed precursor intensity.
#' @examples
#' if (file.exists("PP_newsearch_glyc201.txt")) {
#'   read_protein_prospector("PP_newsearch_glyc201.txt")
#' }
#' @export
read_protein_prospector <- function(
  fp,
  sample_info = NULL,
  glycan_type = "N",
  sample_name_converter = NULL
) {
  fp <- .read_file_input(fp, c(".txt", ".tsv"))
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  types <- readr::cols_only(
    Fraction = "c",
    `MSMS Info` = "c",
    Intensity = "d",
    `DB Peptide` = "c",
    Mods = "c",
    `Glyco Mod` = "c",
    `Acc Num` = "c",
    `Start AA` = "c"
  )
  # The native report includes two unrelated columns both named Num Unique.
  df <- readr::read_tsv(
    fp,
    col_types = types,
    name_repair = "minimal",
    progress = FALSE
  )
  readr::stop_for_problems(df)
  checkmate::assert_names(names(df), permutation.of = names(types$cols))
  checkmate::assert_false(anyNA(df))
  checkmate::assert_numeric(df$Intensity, finite = TRUE, lower = 0)
  if (anyDuplicated(df[c("Fraction", "MSMS Info")])) {
    cli::cli_abort("Expected one Protein Prospector match per spectrum.")
  }
  data <- .tidy_prospector(df) |>
    dplyr::group_by(dplyr::across(-"Intensity")) |>
    dplyr::summarise(value = sum(.data$Intensity), .groups = "drop")
  out <- .aligned_features(
    dplyr::select(data, -"sample", -"value"),
    data$sample,
    data$value,
    unique(df$Fraction),
    sample_name_converter
  )
  vars <- out$var_info
  vars$glycan_composition <- .prospector_composition(vars$glycan_composition)
  .new_glycoproteomic_se(
    out$expr_mat,
    .process_sample_info(sample_info, colnames(out$expr_mat)),
    vars,
    glycan_type,
    "label-free"
  )
}

.tidy_prospector <- function(df) {
  glycan <- df[["Glyco Mod"]]
  marker <- stringr::str_match(
    df$Mods,
    "(?:^|;)([A-Za-z0-9]+)\\*@([0-9|]*)(?:;|$)"
  )
  if (
    anyNA(marker) ||
      any(marker[, 2] != glycan) ||
      any(stringr::str_count(df$Mods, "\\*@") != 1L)
  ) {
    cli::cli_abort("Expected a single starred modification matching Glyco Mod.")
  }
  peptide <- df[["DB Peptide"]]
  sites <- marker[, 3]
  sites[!grepl("^[0-9]+$", sites)] <- NA_character_
  site <- as.integer(sites)
  if (any(site < 1L | site > nchar(peptide), na.rm = TRUE)) {
    cli::cli_abort("Protein Prospector site outside the peptide.")
  }
  acc <- df[["Acc Num"]]
  starts <- df[["Start AA"]]
  if (
    any(!grepl("^[1-9][0-9]*(,[1-9][0-9]*)*$", starts)) ||
      any(stringr::str_count(acc, ",") != stringr::str_count(starts, ","))
  ) {
    cli::cli_abort("Expected one start per Protein Prospector accession.")
  }
  tibble::tibble(
    sample = df$Fraction,
    peptide = peptide,
    modifications = df$Mods,
    protein_group = chartr(",", ";", acc),
    protein = sub(",.*", "", acc),
    protein_starts = chartr(",", ";", starts),
    peptide_site = site,
    protein_site = as.integer(sub(",.*", "", starts)) + site - 1L,
    glycan_composition = glycan,
    Intensity = df$Intensity
  )
}

.prospector_composition <- function(x) {
  codes <- stringr::str_replace_all(
    x,
    c(HexNAc = "N", Hex = "H", Fuc = "F", NeuAc = "A", NeuGc = "G")
  )
  if (
    any(!grepl("^([NHFAG][0-9]*)+$", codes)) ||
      any(grepl("([NHFAG]).*\\1", codes))
  ) {
    cli::cli_abort("Unsupported Protein Prospector composition.")
  }
  glyrepr::as_glycan_composition(gsub(
    "(?<=[NHFAG])(?![0-9])",
    "1",
    codes,
    perl = TRUE
  ))
}
