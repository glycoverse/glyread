# First 3 library entries plus one NeuGc entry, all columns retained.
# https://github.com/MingqiLiu/GlycoNote/blob/db3a9458c990ceeb367679e758d8b39402b8d172/Manual-example-Glyconote-Result-MS2.xlsx
test_that("GlycoNote uses summed MS/MS intensities, not RT bins", {
  fp <- test_path("data", "glyconote.xlsx")
  x <- read_glyconote(fp)
  expect_s4_class(x, "GlycomicSE")
  expect_equal(colnames(x), "glyconote")
  expect_equal(dim(x), c(4, 1))
  v <- .test_var_info(x)
  expect_equal(v$glycan_mass[1], 2224.8112)
  expect_equal(
    as.character(v$glycan_composition[1]),
    "Hex(5)HexNAc(4)dHex(2)NeuAc(1)"
  )
  expect_match(as.character(v$glycan_composition[4]), "NeuGc(1)", fixed = TRUE)
  expect_equal(unname(.test_expr_mat(x)[c(1, 4), 1]), c(9005650.6, 754341.4))
})

test_that("named GlycoNote replicates align with sample data", {
  fp <- test_path("data", "glyconote.xlsx")
  x <- read_glyconote(
    c(a = fp, b = fp),
    data.frame(sample = c("B", "A")),
    sample_name_converter = toupper
  )
  expect_equal(colnames(x), c("B", "A"))
  expect_equal(.test_expr_mat(x)[, 1], .test_expr_mat(x)[, 2])
  expect_error(read_glyconote(c(fp, fp)))
})

test_that("GlycoNote parses header order and rejects invalid counts", {
  df <- data.frame(
    counts = "2_5",
    Description = "H5N2",
    `Glycan mass` = "1234",
    `Total MS/MS intensity` = "12",
    check.names = FALSE
  )
  expect_equal(.tidy_glyconote(df, c("HexNAc", "Hex"))$composition, "H(5)N(2)")
  expect_error(.tidy_glyconote(df, c("Hex", "Other")), "header")
  expect_error(.tidy_glyconote(df, "Hex"), "count")
  df[[4]] <- "malformed"
  expect_error(.tidy_glyconote(df, c("Hex", "HexNAc")))
})
