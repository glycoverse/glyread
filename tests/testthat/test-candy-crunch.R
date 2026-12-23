test_that("batch tables preserve peaks and align only the run abundances", {
  x <- read_candy_crunch(
    test_path("data/candy-crunch.csv"),
    sample_info = data.frame(
      sample = c("B", "A"),
      group = c("case", "control")
    ),
    glycan_type = "O-GalNAc",
    sample_name_converter = \(s) sub("^Run_", "", s)
  )
  expect_s4_class(x, "GlycomicSE")
  .expect_reader_metadata(
    x,
    list(exp_type = "glycomics", glycan_type = "O-GalNAc")
  )
  expect_identical(colnames(x), c("B", "A"))
  expect_equal(.test_sample_info(x)$group, factor(c("case", "control")))
  expect_equal(
    unname(.test_expr_mat(x)),
    matrix(c(21.3, 3.4, 70.3, 5, 15.2, 0, 84.8, NA), ncol = 2)
  )
  info <- .test_var_info(x)
  expect_identical(anyDuplicated(rownames(x)), 0L)
  expect_equal(info$rt, c(5.4, 6.2, 11.3, 12.1))
  expect_equal(info$mz, c(385.16, 385.16, 676.25, 531.22))
  expect_identical(info$evidence_Run_B[3], "ms1_only")
  expect_equal(
    info$glycan_composition,
    glyrepr::as_glycan_composition(c("H1N1", "H1N1", "H1N1S1", "H1N1F1"))
  )
  expect_s3_class(info$glycan_structure, "glyrepr_structure")
  expect_identical(
    as.character(info$glycan_structure),
    c(rep("Gal(b1-3)GalNAc(?1-", 2), "Neu5Ac(a2-3)Gal(b1-3)GalNAc(?1-", NA)
  )
  expect_true(is.na(info$glycan_structure[4]))
})

test_that("single-run Excel tables use relative abundance and the file stem", {
  x <- read_candy_crunch(test_path("data/candy-crunch.xlsx"), glycan_type = "O")
  expect_identical(colnames(x), "candy-crunch")
  expect_equal(as.numeric(.test_expr_mat(x)), c(30.5, 69.5))
  info <- .test_var_info(x)
  expect_equal(info$abundance, c(3050, 6950))
  expect_equal(info$confidence, c(0.92, 0.88))
  expect_equal(
    info$glycan_composition,
    glyrepr::as_glycan_composition(c("H1N1", "H1N1S1"))
  )
})

test_that("condition labels and CandyCrunch composition codes round-trip", {
  fp <- withr::local_tempfile(fileext = ".csv")
  writeLines(
    c(
      "condition_label,top1_pred,composition,rel_abundance",
      "001,,H5N4F1A1G1S1P1,15",
      "001,,H3N2E1L1,35",
      "001,,\"{'Hex': 3, 'HexNAc': 2, 'Neu5Ac_a2-6': 1, 'Neu5Ac_a2-3': 1}\",50"
    ),
    fp
  )
  x <- read_candy_crunch(fp, parse_structure = FALSE)
  expect_identical(colnames(x), "001")
  info <- .test_var_info(x)
  expect_false("glycan_structure" %in% names(info))
  expect_equal(
    info$glycan_composition,
    glyrepr::as_glycan_composition(c(
      "Hex(5)HexNAc(4)dHex(1)NeuAc(1)NeuGc(1)S(1)P(1)",
      "H3N2S2",
      "H3N2S2"
    ))
  )
})

test_that("legacy batch tables derive composition even when structures are omitted", {
  fp <- withr::local_tempfile(fileext = ".csv")
  writeLines(
    c(
      "top1_pred,run 1,run 2",
      "Man(a1-6)[Man(a1-3)]Man(b1-4)GlcNAc(b1-4)GlcNAc,30,60",
      "Man(a1-3)Man(b1-4)GlcNAc(b1-4)GlcNAc,70,40"
    ),
    fp
  )
  x <- read_candy_crunch(fp, parse_structure = FALSE)
  expect_identical(colnames(x), c("run 1", "run 2"))
  expect_equal(unname(.test_expr_mat(x)), matrix(c(30, 70, 60, 40), ncol = 2))
  info <- .test_var_info(x)
  expect_false("glycan_structure" %in% names(info))
  expect_equal(
    info$glycan_composition,
    glyrepr::as_glycan_composition(c("H3N2", "H2N2"))
  )
})

test_that("unparseable predictions retain the reported composition and peak", {
  fp <- withr::local_tempfile(fileext = ".csv")
  writeLines(
    c(
      "top1_pred,composition,abundance",
      "unknown,H5N2,405",
      "Gal(b1-4)GlcNAc,,65"
    ),
    fp
  )
  expect_warning(x <- read_candy_crunch(fp), "top1_pred")
  info <- .test_var_info(x)
  expect_equal(as.numeric(.test_expr_mat(x)), c(405, 65))
  expect_true(is.na(info$glycan_structure[1]))
  expect_identical(info$top1_pred[1], "unknown")
  expect_equal(
    info$glycan_composition,
    glyrepr::as_glycan_composition(c("H5N2", "H1N1"))
  )
  expect_no_warning(read_candy_crunch(fp, parse_structure = FALSE))
})

test_that("spectral counts are identified when intensities are unavailable", {
  fp <- withr::local_tempfile(fileext = ".csv")
  writeLines(
    c("top1_pred,composition,num_spectra", "Gal(b1-3)GalNAc,H1N1,5"),
    fp
  )
  expect_warning(x <- read_candy_crunch(fp), "num_spectra")
  expect_equal(as.numeric(.test_expr_mat(x)), 5)
})

test_that("invalid CandyCrunch tables fail before returning an assay", {
  fp <- withr::local_tempfile(fileext = ".csv")
  writeLines(c("m/z,RT", "385.16,5.4"), fp)
  expect_error(read_candy_crunch(fp), "top1_pred")
  writeLines("top1_pred,rel_abundance", fp)
  expect_error(read_candy_crunch(fp), "no features")
  writeLines(c("top1_pred,composition,RT,charge", ",H3N2,5.5,-1"), fp)
  expect_error(read_candy_crunch(fp), "abundance column")
  writeLines(c("composition,run1,evidence_run2", "H1N1,12,ms2"), fp)
  expect_error(read_candy_crunch(fp), "run2")
  writeLines(c("composition,run1,run2,evidence_run1", "H1N1,12,8,ms2"), fp)
  expect_error(read_candy_crunch(fp), "evidence columns.*run2")
  writeLines(c("composition,rel_abundance", "H1N1,oops"), fp)
  expect_error(read_candy_crunch(fp), "numeric values")
  writeLines(c("composition,rel_abundance", "H1N1?,30"), fp)
  expect_error(read_candy_crunch(fp), "Invalid CandyCrunch composition")
  writeLines(
    c("composition,condition_label,rel_abundance", "H1N1,A,30", "H1N1,B,15"),
    fp
  )
  expect_error(read_candy_crunch(fp), "multiple runs")
})

test_that("sample information and converted names must match the runs", {
  fp <- test_path("data/candy-crunch.csv")
  expect_error(
    read_candy_crunch(fp, data.frame(sample = "Run_A")),
    "must match"
  )
  expect_error(
    read_candy_crunch(fp, sample_name_converter = \(x) c("A", "A")),
    "duplicated"
  )
  expect_error(read_candy_crunch(fp, parse_structure = NA))
})

test_that("prefixed runs stay distinct after evidence reordering and conversion", {
  fp <- withr::local_tempfile(fileext = ".csv")
  writeLines(c(
    paste0(
      "composition,evidence_QC 1,evidence_QC.1,",
      "evidence_evidence_QC.1,evidence_evidence_QC 1"
    ),
    "H1N1,12,30,ms1_only,ms2",
    "H1N2,,0,ms2,"
  ), fp)
  x <- read_candy_crunch(
    fp,
    sample_name_converter = \(s) sub("^evidence_", "", s),
    sample_info = data.frame(sample = c("QC.1", "QC 1"))
  )
  expect_identical(colnames(x), c("QC.1", "QC 1"))
  expect_equal(unname(.test_expr_mat(x)), matrix(c(30, 0, 12, NA), ncol = 2))
  info <- SummarizedExperiment::rowData(x)
  expect_identical(info[["evidence_evidence_QC 1"]], c("ms2", NA))
  expect_identical(info[["evidence_evidence_QC.1"]], c("ms1_only", "ms2"))
})
