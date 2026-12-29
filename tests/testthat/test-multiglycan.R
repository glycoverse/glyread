# Complete native merged-peak CSVs for scans 1-20000 of PRIDE PXD010454
# MCF7_pMeGlycan_75umC18_NCE10_4h_010417_18_old_more.raw and
# MCF7_pMeGlycan_75umC18_NCE10_4h_010417_18.raw, respectively.
# https://www.ebi.ac.uk/pride/archive/projects/PXD010454
# Generated headlessly with MultiGlycan-ESI 1.7.0.0 and its default list.
# https://github.com/chpaul/MultiGlycan/tree/0123f8bb58a871b0544ac23c6669fd7666a225f7
# https://github.com/chpaul/COL_Lib/tree/9457d287f6ad2922039c3de6e815f999311cfb3c
# The original engine and ExportToCSV wrote both fixtures without editing.
test_that("MultiGlycan reads the preamble and sums LC peaks by composition", {
  fp <- test_path("data", "multiglycan.csv")
  x <- read_multiglycan(fp)
  expect_s4_class(x, "GlycomicSE")
  expect_equal(dim(x), c(2, 1))
  expect_equal(
    colnames(x),
    "MCF7_pMeGlycan_75umC18_NCE10_4h_010417_18_old_more"
  )
  expect_true(S4Vectors::metadata(x)$reduced)
  expect_true(S4Vectors::metadata(x)$permethylated)
  expect_equal(S4Vectors::metadata(x)$measure, "area")
  v <- .test_var_info(x)
  expect_equal(v$composition, c("5-8-2-1-0", "7-6-0-2-0"))
  expect_equal(
    as.character(v$glycan_composition),
    c("Hex(8)HexNAc(5)dHex(2)NeuAc(1)", "Hex(6)HexNAc(7)NeuAc(2)")
  )
  expect_equal(
    unname(.test_expr_mat(x)[, 1]),
    c(229869.4375, 796430.530090332 + 45096.6708984375)
  )
  y <- read_multiglycan(fp, measure = "intensity")
  expect_equal(
    unname(.test_expr_mat(y)[, 1]),
    c(1573977.8125, 6253677.78125 + 1281585.53125)
  )
  expect_error(read_multiglycan(c(fp, fp)))
})

test_that("MultiGlycan retains compositions unique to each native report", {
  files <- test_path("data", c("multiglycan.csv", "multiglycan-run2.csv"))
  x <- read_multiglycan(files)
  expect_equal(dim(x), c(4, 2))
  expect_equal(
    .test_var_info(x)$composition,
    c("5-8-2-1-0", "7-6-0-2-0", "4-3-0-0-0", "10-10-1-4-0")
  )
  expect_equal(unname(.test_expr_mat(x)[3:4, 1]), c(NA_real_, NA_real_))
  expect_equal(
    unname(.test_expr_mat(x)[, 2]),
    c(NA_real_, NA_real_, 101001.1015625, 586.6913528442383 + 3626.093994140625)
  )
})

test_that("MultiGlycan aligns files and distinguishes zero from absence", {
  fp <- test_path("data", "multiglycan.csv")
  raw <- readLines(fp)
  part <- tempfile(fileext = ".csv")
  raw[3] <- "Raw Files:C:\\Study\\run 2.RAW"
  writeLines(sub("229869.4375", "0", raw[1:26], fixed = TRUE), part)
  x <- read_multiglycan(c(fp, part))
  expect_equal(colnames(x)[2], "run 2")
  expect_equal(unname(.test_expr_mat(x)[, 2]), c(0, NA_real_))
  y <- read_multiglycan(c(a = part, b = fp), sample_name_converter = toupper)
  expect_equal(colnames(y), c("A", "B"))
  expect_equal(unname(.test_expr_mat(y)[, 1]), c(0, NA_real_))
  writeLines(raw[1:25], part)
  z <- read_multiglycan(c(empty = part, full = fp))
  expect_equal(dim(z), c(2, 2))
  expect_true(all(is.na(.test_expr_mat(z)[, 1])))
  expect_error(read_multiglycan(part), "No features")
  writeLines(sub("Permethylated:True", "Permethylated:False", raw), part)
  expect_error(read_multiglycan(c(fp, part)), "Inconsistent")
})

test_that("MultiGlycan rejects incomplete headers, counts and invalid areas", {
  raw <- readLines(test_path("data", "multiglycan.csv"))
  temp <- tempfile(fileext = ".csv")
  writeLines(raw[-3], temp)
  expect_error(read_multiglycan(temp), "Raw Files")
  writeLines(raw[-25], temp)
  expect_error(read_multiglycan(temp), "merged peak")
  writeLines(sub("229869.4375", "-1", raw, fixed = TRUE), temp)
  expect_error(read_multiglycan(temp))
  writeLines(sub("229869.4375", "NaN", raw, fixed = TRUE), temp)
  expect_error(read_multiglycan(temp))
  expect_error(.multiglycan_comp("5-8-2-1"), "five")
  expect_error(.multiglycan_comp("0-0-0-0-0"), "five")
  expect_equal(
    as.character(.multiglycan_comp("2-3-0-0-1")),
    "Hex(3)HexNAc(2)NeuGc(1)"
  )
})
