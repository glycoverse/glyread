#' Read SimGlycan ranked MS/MS glycan assignments
#'
#' Read tab-separated SimGlycan 4.5 reports with a grouped header and
#' `File Name@@Scan No` column. Each source file is a sample. The assay
#' records detection once per glycan ID, composition and sequence in a run.
#' Tied candidates remain separate. A precursor's intensity may be shared
#' across candidates or absent, so this reader uses binary detections.
#'
#' @param fp One or more local paths or HTTP(S) URLs to the tab-delimited
#'   CSV, TSV or TXT reports.
#' @param glycan_type Glycan class. Inferred as `"N"` for N-glycan reports
#'   or `"O-GalNAc"` for O-glycan reports by default. Supply a single class
#'   of glycans per import.
#' @param max_rank Include matches with a glycan rank at or below this
#'   value, including ties. Defaults to 1.
#' @inheritParams read_pglyco3
#' @returns A [glyexp::GlycomicSE()] with a binary assay, the original
#'   `glycan_id` and `glycan_sequence` and a parsed `glycan_composition`.
#' @examples
#' if (file.exists("GGpReport4.5.csv")) {
#'   read_simglycan("GGpReport4.5.csv")
#' }
#' @export
read_simglycan <- function(
  fp,
  sample_info = NULL,
  glycan_type = NULL,
  sample_name_converter = NULL,
  max_rank = 1L
) {
  checkmate::assert_character(
    fp,
    min.len = 1L,
    any.missing = FALSE,
    min.chars = 1L
  )
  checkmate::assert_count(max_rank, positive = TRUE)
  data <- dplyr::bind_rows(lapply(unname(fp), .read_simglycan_df))
  samples <- unique(data$sample)
  data <- data[data$rank <= max_rank, ]
  if (!nrow(data)) {
    cli::cli_abort("No passing SimGlycan matches.")
  }
  classes <- unique(data$class)
  if (
    length(classes) != 1L ||
      !classes %in% c("Glycoprotein; N-glycan", "Glycoprotein; O-glycan")
  ) {
    cli::cli_abort("Expected a single N- or O-glycan class in SimGlycan.")
  }
  is_n <- classes == "Glycoprotein; N-glycan"
  if (is.null(glycan_type)) {
    glycan_type <- if (is_n) "N" else "O-GalNAc"
  }
  .validate_read_args(
    sample_info,
    glycan_type = glycan_type,
    sample_name_converter = sample_name_converter
  )
  if (is_n != (glycan_type == "N")) {
    cli::cli_abort("Inconsistent SimGlycan glycan class.")
  }
  hits <- dplyr::distinct(dplyr::select(data, -"rank", -"class"))
  out <- .aligned_features(
    dplyr::select(hits, -"sample"),
    hits$sample,
    rep(1, nrow(hits)),
    samples,
    sample_name_converter
  )
  out$expr_mat[is.na(out$expr_mat)] <- 0
  vars <- out$var_info
  vars$glycan_composition <- do.call(
    c,
    lapply(vars$composition, .simglycan_composition)
  )
  x <- .new_glycomic_se(
    out$expr_mat,
    .process_sample_info(sample_info, colnames(out$expr_mat)),
    vars,
    glycan_type
  )
  S4Vectors::metadata(x)$quant_method <- "identification"
  x
}

.read_simglycan_df <- function(fp) {
  fp <- .read_file_input(fp, c(".csv", ".tsv", ".txt"))
  df <- readr::read_tsv(
    fp,
    skip = 1,
    quote = "",
    progress = FALSE,
    name_repair = "unique_quiet",
    col_types = readr::cols_only(
      `File Name@Scan No` = "c",
      `Glycan ID` = "c",
      Composition = "c",
      `Glycan Sequence` = "c",
      `Glycan Rank` = "i",
      Class = "c"
    )
  )
  readr::stop_for_problems(df)
  checkmate::assert_names(
    names(df),
    must.include = c(
      "File Name@Scan No",
      "Glycan ID",
      "Composition",
      "Glycan Sequence",
      "Glycan Rank",
      "Class"
    )
  )
  run <- stringr::str_match(df[["File Name@Scan No"]], "^(.+)@Scan[0-9]+@.+$")[,
    2
  ]
  checkmate::assert_character(run, any.missing = FALSE)
  empty <- df[["Glycan ID"]] %in% "No Results Found"
  if (anyNA(df[!empty, ])) {
    cli::cli_abort("Incomplete SimGlycan assignment.")
  }
  ranks <- df[["Glycan Rank"]]
  checkmate::assert_integer(ranks[!empty], lower = 1L)
  ranks[empty] <- Inf
  tibble::tibble(
    sample = run,
    rank = ranks,
    glycan_id = df[["Glycan ID"]],
    composition = df$Composition,
    glycan_sequence = df[["Glycan Sequence"]],
    class = df$Class
  )
}

.simglycan_composition <- function(x) {
  codes <- c(
    Glc = "Hex",
    Gal = "Hex",
    Man = "Hex",
    GlcNAc = "HexNAc",
    GalNAc = "HexNAc",
    Fuc = "dHex",
    NeuAc = "NeuAc",
    NeuGc = "NeuGc",
    KDN = "Kdn"
  )
  pattern <- "\\(([A-Za-z]+)\\)([0-9]+)"
  parts <- stringr::str_match_all(x, pattern)[[1]]
  residues <- unname(codes[parts[, 2]])
  if (!nrow(parts) || anyNA(residues) || nzchar(trimws(gsub(pattern, "", x)))) {
    cli::cli_abort("Unsupported SimGlycan composition.")
  }
  sums <- rowsum(as.integer(parts[, 3]), residues)
  glyrepr::as_glycan_composition(structure(
    as.integer(sums),
    names = rownames(sums)
  ))
}
