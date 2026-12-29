# GlycanDIA Finder example, data rows 1, 2, 4 and 6, normalized line endings.
# https://github.com/ChenfengZhao/GlycanDIAFinder/blob/e6dbb2cb27871a7e9393dfbe6249bca9aab00a37/ExampleDataset/Results/Glycan_composition_combined.csv
test_that("GlycanDIA reads absolute heights and preserves library rows", {
  fp <- test_path("data", "glycandia.csv")
  x <- read_glycandia(fp)
  expect_s4_class(x, "GlycomicSE")
  expect_equal(colnames(x), "stagger_Nglycan_ExampleData")
  expect_equal(.test_metadata(x)$ms_level, "MS2")
  expect_equal(
    unname(.test_expr_mat(x)[, 1]),
    c(42109667.89766658, 0, 2098902.9986855034, 16263578.719833357)
  )
  vars <- .test_var_info(x)
  expect_equal(vars$variable[1], "5_4_0_1-0")
  expect_equal(vars$note[1], "Sialylated")
  expect_equal(
    as.character(vars$glycan_composition)[1:2],
    c("Hex(5)HexNAc(4)NeuAc(1)", "Hex(5)HexNAc(2)")
  )
  x1 <- read_glycandia(
    fp,
    data.frame(sample = "A"),
    sample_name_converter = function(x) "A",
    ms_level = "MS1"
  )
  expect_equal(unname(.test_expr_mat(x1)[1, 1]), 46234291.350507565)
})

test_that("GlycanDIA honors sample order and composition offsets", {
  x <- readLines(test_path("data", "glycandia.csv"))
  fp <- tempfile(fileext = ".csv")
  x[2] <- sub("5_4_0_1-0", "5_4_0_1_2--1.75", x[2], fixed = TRUE)
  writeLines(
    paste0(x, c(",Height (MS2)_Data File B", ",1", ",2", ",3", ",4")),
    fp
  )
  y <- read_glycandia(
    fp,
    data.frame(sample = c("B", "stagger_Nglycan_ExampleData"))
  )
  expect_equal(unname(.test_expr_mat(y)[, 1]), as.numeric(1:4))
  expect_equal(.test_var_info(y)$addon_mass[1], -1.75)
  expect_match(
    as.character(.test_var_info(y)$glycan_composition[1]),
    "NeuGc(2)",
    fixed = TRUE
  )
  writeLines(x[c(1, 2, 2)], fp)
  expect_error(read_glycandia(fp))
  writeLines(sub("5_2_0_0-0", "bad", x), fp)
  expect_error(read_glycandia(fp), "compound")
  writeLines(sub("Height (MS2)_", "Other", x, fixed = TRUE), fp)
  expect_error(read_glycandia(fp), "height columns")
})
