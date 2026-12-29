# GPQuest 2.0, PRIDE PXD030036, GPQuest_results.rar, run1.csv
# Original rows 1, 12, 13, 17, 23, 34, 2225 and 3241 (excluding the header).
# https://www.ebi.ac.uk/pride/archive/projects/PXD030036
test_that("GPQuest reads selected assignments and excludes decoys with normal status", {
  fp <- test_path("data", "gpquest.csv")
  x <- read_gpquest(c(a = fp, b = fp), sample_name_converter = toupper)
  expect_s4_class(x, "GlycoproteomicSE")
  expect_equal(dim(x), c(4L, 2L))
  expect_equal(colnames(x), c("A", "B"))
  expect_equal(sum(.test_expr_mat(x)), 8)
  v <- .test_var_info(x)
  expect_equal(v$protein, c("P43307", "Q5UCC4", "P69849", "Q9NX62"))
  expect_equal(v$protein_group[3], "P69849;Q15155;Q5JPE7")
  expect_true(all(is.na(v$protein_site)))
  expect_equal(as.character(v$glycan_composition[1]), "Hex(3)HexNAc(4)dHex(3)")
  expect_equal(nrow(read_gpquest(fp, fdr = .0102)), 5L)
  o <- read_gpquest(fp, glycan_type = "O-GalNAc")
  expect_equal(.test_var_info(o)$protein, "Q5UCC4")
  expect_equal(colnames(o), "gpquest")
})

test_that("GPQuest TMT sums each spectrum once by channel", {
  fp <- test_path("data", "gpquest.csv")
  x <- read_gpquest(fp, quant_method = "TMT")
  expect_equal(dim(x), c(4L, 10L))
  expect_equal(.test_metadata(x)$quant_method, "TMT")
  expect_equal(colnames(x)[1:3], c("126", "127C", "127N"))
  expect_equal(unname(.test_expr_mat(x)[1, 1:3]), c(12827.4541, 0, 9749.1494))
  expect_equal(unname(.test_expr_mat(x)[4, 1]), 9916.8955 + 12273.7871)
  expect_error(read_gpquest(c(fp, fp), quant_method = "TMT"))
})

test_that("GPQuest does not align channels by position", {
  data <- .gpquest_hits(test_path("data", "gpquest.csv"), "N", .01)[4:5, ]
  data$reporters <- c("126/2;127C/0", "127C/1;126/3")
  x <- .gpquest_tmt(data, NULL, "N", NULL)
  expect_equal(unname(.test_expr_mat(x)[1, ]), c(5, 1))
  data$reporters[1] <- "126/2;127N/3"
  expect_error(.gpquest_tmt(data, NULL, "N", NULL), "channels")
  data$reporters[1] <- NA_character_
  expect_error(.gpquest_tmt(data, NULL, "N", NULL), "complete TMT")
})
