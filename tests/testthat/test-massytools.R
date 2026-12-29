# First two spectra and preceding metadata from two MassyTools 0.1-alpha1
# (200316a) summary exports with and without background subtraction.
# Official demo .xy files, analytes.txt, default settings, no calibration.
# https://github.com/Tarskin/MassyTools/tree/6e3c43b9be1a70a6e2af8c29333b9209c3f325b2/demo%20data
test_that("MassyTools uses absolute areas and retains derivatizations", {
  fp <- test_path("data", "massytools.txt")
  x <- read_massytools(fp)
  expect_s4_class(x, "GlycomicSE")
  expect_equal(dim(x), c(11, 2))
  expect_equal(colnames(x), c("A10_0_A10_1", "A11_0_A11_1"))
  expect_false(.test_metadata(x)$background_subtracted)
  expect_equal(unname(.test_expr_mat(x)[1, 1]), 65.82617692307693)
  v <- .test_var_info(x)
  expect_equal(v$mz[1], 1257.4226475152202)
  expect_equal(v$analyte[8], "H6N5E2L1")
  expect_equal(c(v$nE[8], v$nL[8], v$charge[8]), c(2, 1, 1))
  expect_equal(as.character(v$glycan_composition[8]), "Hex(6)HexNAc(5)NeuAc(3)")
  expect_error(.massytools_analytes("H5N2Custom1"), "Unsupported")
})

test_that("negative MassyTools corrected areas are missing with a warning", {
  fp <- test_path("data", "massytools-corrected.txt")
  expect_warning(
    x <- read_massytools(fp, sample_name_converter = tolower),
    "11 negative"
  )
  expect_true(.test_metadata(x)$background_subtracted)
  expect_equal(sum(is.na(.test_expr_mat(x))), 11)
  expect_equal(colnames(x)[1], "a10_0_a10_1")
  expect_equal(unname(.test_expr_mat(x)[3, 1]), 62.28180197619523)
})

test_that("MassyTools rejects other sections and malformed values", {
  fp <- tempfile(fileext = ".txt")
  lines <- readLines(test_path("data", "massytools.txt"))
  writeLines(sub("^Intensities", "Relative Intensities", lines), fp)
  expect_error(read_massytools(fp), "absolute")
  writeLines(sub("65.82617692307693", "oops", lines, fixed = TRUE), fp)
  expect_error(read_massytools(fp), "Invalid intensity")
  writeLines(sub("65.82617692307693", "-1", lines, fixed = TRUE), fp)
  expect_error(read_massytools(fp), "Negative")
  writeLines(c(lines, "broken"), fp)
  expect_error(read_massytools(fp), "width")
  writeLines(sub("Exact m/z", "wrong", lines, fixed = TRUE), fp)
  expect_error(read_massytools(fp), "annotation")
  writeLines(sub("1z", "z", lines, fixed = TRUE), fp)
  expect_error(read_massytools(fp), "charge")
})
