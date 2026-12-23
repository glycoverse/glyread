# See data/candy-crunch-106/README.md for the spectra and export settings.
.cc_export <- function(file) {
  test_path("data", "candy-crunch-106", file)
}

test_that("CandyCrunch 1.0.6 preserves run names and evidence in both formats", {
  for (type in c("O", "N")) {
    if (type == "O") {
      fp <- .cc_export("GPST000169_O.csv")
      raw <- utils::read.csv(fp, check.names = FALSE, na.strings = "")
      n <- 36L
      missing <- c(15, 13, 14, 20)
    } else {
      fp <- .cc_export("GPST000169_N.xlsx")
      raw <- readxl::read_xlsx(fp, .name_repair = "minimal")
      n <- 154L
      missing <- c(79, 63, 92, 62)
    }

    # All eight filenames contain "Lysis treated". Spaces must survive in
    # both assay column names and the corresponding rowData fields.
    evidence <- grep("^evidence_", names(raw), value = TRUE)
    runs <- sub("^evidence_", "", evidence)
    x <- read_candy_crunch(fp, glycan_type = type)
    a <- .test_expr_mat(x)
    # Inspect the original DataFrame before any conversion can repair names.
    info <- SummarizedExperiment::rowData(x)
    expect_identical(dim(a), c(n, 4L))
    expect_identical(colnames(a), runs)
    expect_equal(unname(a), unname(as.matrix(raw[runs])))
    expect_equal(unname(colSums(is.na(a))), missing)
    expect_identical(info$flag, raw$flag)
    expect_identical(info$top1_pred, raw$top1_pred)
    expect_false(anyNA(info$glycan_composition))
    expect_identical(is.na(info$glycan_structure), is.na(raw$top1_pred))
    expect_identical(grep("^evidence_", names(info), value = TRUE), evidence)
    for (field in evidence) {
      expect_identical(info[[field]], raw[[field]], info = field)
    }
  }
})

test_that("a run named evidence_ctrl has its own evidence column", {
  fp <- .cc_export("collision.csv")
  x <- read_candy_crunch(fp, glycan_type = "O", parse_structure = FALSE)
  raw <- utils::read.csv(fp, check.names = FALSE)
  runs <- c("evidence_ctrl", "002")
  expect_identical(colnames(x), runs)
  expect_equal(unname(.test_expr_mat(x)), unname(as.matrix(raw[runs])))
  info <- SummarizedExperiment::rowData(x)
  expect_false("evidence_ctrl" %in% names(info))
  expect_identical(info$evidence_evidence_ctrl, raw$evidence_evidence_ctrl)
  expect_identical(info$evidence_002, raw$evidence_002)
})

test_that("browser CSV and Excel exports preserve the same PGM peaks", {
  csv <- read_candy_crunch(
    .cc_export("self_test_candycrunch.csv"), glycan_type = "O"
  )
  xl <- read_candy_crunch(
    .cc_export("self_test_candycrunch.xlsx"), glycan_type = "O"
  )
  expect_identical(dim(csv), c(27L, 1L))
  expect_identical(colnames(csv), "self_test_candycrunch")
  expect_equal(.test_expr_mat(csv), .test_expr_mat(xl))
  expect_equal(sum(.test_expr_mat(csv)), 100)
  info <- .test_var_info(csv)
  expect_identical(info$top1_pred, .test_var_info(xl)$top1_pred)
  expect_identical(info$glytoucan_id[1], "G60713GB")
  expect_equal(
    info$glycan_composition[c(22, 25)],
    glyrepr::as_glycan_composition(c(
      "Hex(2)HexNAc(2)dHex(2)S(1)",
      "Hex(2)HexNAc(2)dHex(1)NeuAc(1)"
    ))
  )
})
