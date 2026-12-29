#' Read GPSeeker N-glycopeptide search candidates
#'
#' Import a tab-delimited GPSeeker spectrum match table. Use a forward
#' search report and apply any required FDR filtering before import.
#' Known reverse database markers (`_reverse_` and `_r_`) are rejected.
#' The reader cannot establish a false discovery rate from `TopN`.
#'
#' A one in the assay means the run contains at least one matching candidate.
#' Several linkage candidates can share a rank for the same spectrum.
#' Each distinct `g-Linkage.` string remains separate in `glycan_linkage`,
#' even when compositions agree. A match is not proof of a unique structure.
#' Peptide positions are calculated from `GlycoSite` and `Start`.
#'
#' @param fp Local path or HTTP(S) URL to a GPSeeker TXT or TSV file.
#' @param top_n Largest `TopN` rank to keep. Defaults to 1, including ties.
#' @param sample_name_converter Optional function applied to the file
#'   basenames in `Dataset`, including extensions.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycoproteomicSE()] of binary N-glycopeptide detections.
#' @examples
#' if (file.exists("TR1_LF.txt")) {
#'   read_gpseeker("TR1_LF.txt")
#' }
#' @export
read_gpseeker <- function(
  fp,
  sample_info = NULL,
  sample_name_converter = NULL,
  top_n = 1L
) {
  fp <- .read_file_input(fp, c(".txt", ".tsv"))
  .validate_read_args(
    sample_info,
    sample_name_converter = sample_name_converter
  )
  checkmate::assert_count(top_n, positive = TRUE)
  df <- .read_gpseeker_df(fp)
  if (any(grepl("(^|_)(reverse|r)(_|$)", df$Database, ignore.case = TRUE))) {
    cli::cli_abort("Please supply a forward GPSeeker search.")
  }
  datasets <- unique(df$Dataset)
  samples <- .reader_samples(
    basename(chartr("\\", "/", datasets)),
    sample_name_converter
  )
  df <- df[df$TopN <= top_n, ]
  hits <- .tidy_gpseeker(df)
  hits$sample <- samples[match(df$Dataset, datasets)]
  .identification_se(hits, samples, sample_info, "N")
}

.read_gpseeker_df <- function(fp) {
  types <- readr::cols_only(
    Dataset = "c",
    Database = "c",
    `p-Seq.` = "c",
    `p-PTMs` = "c",
    `g-Linkage.` = "c",
    Composition = "c",
    TopN = "i",
    GlycoSite = "i",
    `Accession Number` = "c",
    Start = "i",
    End = "i"
  )
  # Unnamed diagnostic ion columns may follow End in the original TXT.
  df <- readr::read_tsv(
    fp,
    col_types = types,
    quote = "",
    name_repair = "unique_quiet",
    progress = FALSE
  )
  readr::stop_for_problems(df)
  checkmate::assert_names(names(df), permutation.of = names(types$cols))
  checkmate::assert_false(anyNA(df))
  checkmate::assert_integer(df$TopN, lower = 1L)
  df
}

.tidy_gpseeker <- function(df) {
  peptide <- df[["p-Seq."]]
  site <- df$GlycoSite - df$Start + 1L
  if (
    any(
      df$Start < 1L |
        df$End - df$Start + 1L != nchar(peptide) |
        site < 1L |
        site > nchar(peptide) |
        substr(peptide, site, site) != "N"
    )
  ) {
    cli::cli_abort("Inconsistent GPSeeker peptide or glycosite coordinates.")
  }
  if (any(!grepl("^N[0-9]+H[0-9]+F[0-9]+S[0-9]+$", df$Composition))) {
    cli::cli_abort("Unsupported GPSeeker composition.")
  }
  composition <- gsub("[NHFS]0(?=[A-Z]|$)", "", df$Composition, perl = TRUE)
  checkmate::assert_character(composition, min.chars = 1L)
  tibble::tibble(
    protein = df[["Accession Number"]],
    protein_site = df$GlycoSite,
    peptide = peptide,
    peptide_site = site,
    modifications = df[["p-PTMs"]],
    glycan_composition = composition,
    glycan_linkage = df[["g-Linkage."]]
  )
}
