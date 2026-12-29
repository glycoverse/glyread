# Loponte et al., https://doi.org/10.5281/zenodo.14630509 (CC BY 4.0).
# Exported 241121_011200_Analysis_N_glycans.gg with GlycoGenius 1.2.5
# (ppm -10 to 10, isotope 0.8, curve 0, S/N 3). CSV keeps first three peaks
# and first ambiguous feature. XLSX keeps index and first three composition
# rows per sample. No abundance values edited.
test_that("GlycoGenius CSV keeps peak, linkage and ambiguity information", {
  fp <- test_path("data", "glycogenius.csv")
  expect_warning(x <- read_glycogenius(fp), "ambiguous")
  expect_s4_class(x, "GlycomicSE")
  expect_equal(dim(x), c(4L, 3L))
  expect_equal(.test_sample_info(x)$glycogenius_group, rep("Ungrouped", 3))
  expect_equal(unname(.test_expr_mat(x)[1, ]), c(146191.5, 0, 147655.16))
  v <- .test_var_info(x)
  expect_equal(v$rt, c(39.12, 44.72, 40.75, 43.27))
  expect_equal(v$glycan[4], "H4N4Am1E1F1/H4N7F1")
  expect_true(is.na(v$glycan_composition[4]))
  expect_equal(
    as.character(v$glycan_composition[2:3]),
    c("Hex(10)HexNAc(3)dHex(2)NeuAc(1)", "Hex(10)HexNAc(3)dHex(2)NeuAc(2)")
  )
})

test_that("GlycoGenius joins AUC sheets by glycan and index", {
  x <- read_glycogenius(
    test_path("data", "glycogenius.xlsx"),
    sample_info = data.frame(sample = c("s3", "s2", "s1")),
    sample_name_converter = function(x) paste0("s", seq_along(x))
  )
  expect_equal(dim(x), c(7L, 3L))
  expect_equal(
    unname(.test_expr_mat(x)["H10N2", ]),
    c(147655.16, 151964.56, 146191.5)
  )
  expect_equal(unname(.test_expr_mat(x)["H10N3Am1F2", ]), c(NA, NA, 30553.7))
  expect_true(all(is.na(.test_var_info(x)$rt)))
})

test_that("GlycoGenius handles composition tables and rejects invalid data", {
  fp <- tempfile(fileext = ".csv")
  writeLines(
    c("Sample,a,b", "Group,t,c", "H3N2Am1E1,1,2", "Internal Standard,5,6"),
    fp
  )
  x <- read_glycogenius(fp, data.frame(sample = c("b", "a")))
  expect_equal(.test_sample_info(x)$glycogenius_group, c("c", "t"))
  expect_equal(
    as.character(.test_var_info(x)$glycan_composition),
    "Hex(3)HexNAc(2)NeuAc(2)"
  )
  writeLines(c("Sample,a,b", "Group,t,c", "H3N2,?,2"), fp)
  expect_error(read_glycogenius(fp), "abundance")
  writeLines(c("Sample,a,b", "Group,t,c", "H3N2Z1,1,2"), fp)
  expect_error(read_glycogenius(fp), "label")
  writeLines(c("Sample,a,b", "H3N2,1,2"), fp)
  expect_error(read_glycogenius(fp), "headers")
})
