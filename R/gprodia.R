#' Read an aligned GproDIA report
#'
#' Imports the tab-separated `*_aligned.tsv` output of GproDIA after
#' multi-run alignment, with or without glycoform inference. Uses MS2
#' `Intensity` and the reported `filename` (including its extension).
#' Peptide and glycan decoys are excluded. No additional score cutoff is
#' imposed. Missing measurements remain missing.
#'
#' Each row represents an aligned precursor and its reported glycan.
#' Different charge states, modified sequences, alignment clusters and
#' inferred glycan structures remain separate. `glycan_topology` preserves
#' the original string even when parsing is disabled. In the N-glycopeptide
#' library, J represents N. The first listed protein and its corresponding
#' site are used for the standard fields. All candidate accessions and
#' sites are retained in `protein_group` and `protein_sites` in source order.
#'
#' @param fp Local path or HTTP(S) URL to an aligned GproDIA TSV file.
#' @inheritParams read_pglyco3
#' @param parse_structure Also parse the reported topology into a
#'   `glycan_structure` column using [glyparse::parse_pglyco_struc()].
#' @returns A [glyexp::GlycoproteomicSE()] of label-free N-glycopeptide intensities.
#' @examples
#' if (file.exists("serum_uis_aligned.tsv")) {
#'   read_gprodia("serum_uis_aligned.tsv")
#' }
#' @export
read_gprodia <- function(
  fp,
  sample_info = NULL,
  sample_name_converter = NULL,
  parse_structure = TRUE
) {
  fp <- .read_file_input(fp, ".tsv")
  .validate_read_args(
    sample_info,
    sample_name_converter = sample_name_converter,
    parse_structure = parse_structure
  )
  checkmate::assert_flag(parse_structure)
  df <- .read_gprodia_df(fp)
  samples <- unique(df$filename)
  targets <- df$decoy == 0L & df$decoy_peptide == 0L & df$decoy_glycan == 0L
  df <- df[targets, ]
  out <- .aligned_features(
    .tidy_gprodia(df),
    df$filename,
    df$Intensity,
    samples,
    sample_name_converter
  )
  vars <- out$var_info
  vars$glycan_composition <- .convert_pglyco3_comp(vars$glycan_composition)
  if (parse_structure) {
    topologies <- unique(vars$glycan_topology)
    vars$glycan_structure <- glyparse::parse_pglyco_struc(topologies)[match(
      vars$glycan_topology,
      topologies
    )]
  }
  info <- .process_sample_info(sample_info, colnames(out$expr_mat))
  .new_glycoproteomic_se(out$expr_mat, info, vars, "N", "label-free")
}

.read_gprodia_df <- function(fp) {
  types <- readr::cols_only(
    transition_group_id = "c",
    align_clusterid = "c",
    decoy = "i",
    decoy_peptide = "i",
    decoy_glycan = "i",
    filename = "c",
    Sequence = "c",
    FullPeptideName = "c",
    GlycanStruct = "c",
    GlycanComposition = "c",
    GlycanSite = "i",
    Charge = "i",
    ProteinName = "c",
    ProteinGlycoSite = "c",
    Intensity = "d"
  )
  df <- readr::read_tsv(
    fp,
    col_types = types,
    name_repair = "check_unique",
    progress = FALSE
  )
  checkmate::assert_names(names(df), must.include = names(types$cols))
  readr::stop_for_problems(df)
  for (field in setdiff(names(df), "Intensity")) {
    checkmate::assert_false(anyNA(df[[field]]))
  }
  for (field in c("decoy", "decoy_peptide", "decoy_glycan")) {
    checkmate::assert_subset(df[[field]], c(0L, 1L))
  }
  df
}

.tidy_gprodia <- function(df) {
  if (
    any(!grepl("^([HNAFG]\\([0-9]+\\))+$", df$GlycanComposition)) ||
      any(grepl("([HNAFG]).*\\1", df$GlycanComposition))
  ) {
    cli::cli_abort("Unsupported GproDIA glycan composition.")
  }
  peptide <- chartr("J", "N", df$Sequence)
  if (
    any(
      substr(peptide, df$GlycanSite, df$GlycanSite) != "N" | df$GlycanSite < 1L
    )
  ) {
    cli::cli_abort("Expected an N-glycosylation site in each peptide.")
  }
  proteins <- chartr("/", ";", df$ProteinName)
  sites <- chartr("/", ";", df$ProteinGlycoSite)
  if (
    any(!grepl("^[0-9]+(;[0-9]+)*$", sites)) ||
      any(stringr::str_count(proteins, ";") != stringr::str_count(sites, ";"))
  ) {
    cli::cli_abort("Expected one protein site per GproDIA protein.")
  }
  group <- stringr::str_replace_all(
    proteins,
    "(^|;)>?(?:sp|tr)\\|([^|;]+)\\|[^;]*",
    "\\1\\2"
  )
  tibble::tibble(
    transition_group_id = df$transition_group_id,
    alignment_cluster = df$align_clusterid,
    peptide = peptide,
    modified_peptide = df$FullPeptideName,
    charge = df$Charge,
    peptide_site = df$GlycanSite,
    protein = sub(";.*", "", group),
    protein_site = as.integer(sub(";.*", "", sites)),
    protein_group = group,
    protein_sites = sites,
    glycan_composition = df$GlycanComposition,
    glycan_topology = df$GlycanStruct
  )
}
