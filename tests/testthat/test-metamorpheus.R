# MetaMorpheus upstream test reports, first five O and first two N PSMs
# (line endings normalized and trailing tabs removed).
# https://github.com/smith-chem-wisc/MetaMorpheus/tree/a9c3f8f3f04337486f3f4bc6c8ce7551091481f6/MetaMorpheus/Test
# TestData/oglyco.psmtsv and GlycoTestData/nglyco_f5.psmtsv
test_that("O-Pair localization is distinct from placeholder modified positions", {
  x <- read_metamorpheus(test_path("data", "metamorpheus-o.psmtsv"))
  expect_s4_class(x, "GlycoproteomicSE")
  expect_equal(dim(x), c(4L, 4L))
  expect_equal(.test_metadata(x)$glycan_type, "O-GalNAc")
  expect_equal(.test_metadata(x)$quant_method, "identification")
  expect_equal(unname(.test_expr_mat(x)[1, ]), c(1, 0, 0, 1))
  v <- .test_var_info(x)
  expect_equal(v$protein_group[2], "A2AS86;P55095")
  expect_equal(v$peptide_site, c(24L, NA, NA, NA))
  expect_equal(v$protein_site, c(79L, NA, NA, NA))
  expect_equal(v$localization_level[1:2], c("Level1b", "Level3"))
  expect_equal(as.character(v$glycan_composition[1]), "Hex(1)HexNAc(1)NeuAc(2)")
  expect_equal(sum(.test_expr_mat(x)), 5)
})

test_that("N glyco markers map to protein coordinates", {
  fp <- test_path("data", "metamorpheus-n.psmtsv")
  x <- read_metamorpheus(
    fp,
    data.frame(sample = "A"),
    sample_name_converter = function(x) "A"
  )
  expect_equal(.test_metadata(x)$glycan_type, "N")
  expect_equal(.test_var_info(x)$protein_site, c(1388L, 1007L))
  expect_equal(.test_var_info(x)$peptide_site, c(9L, 11L))
  expect_equal(
    as.character(.test_var_info(x)$glycan_composition[2]),
    "Hex(4)HexNAc(5)dHex(1)"
  )
  expect_error(read_metamorpheus(fp, glycan_type = "O-GalNAc"), "Inconsistent")
})

test_that("MetaMorpheus filters decoys and high q-values without losing runs", {
  text <- readLines(test_path("data", "metamorpheus-o.psmtsv"))
  text[3] <- sub("\tT\t0\t", "\tD\t0\t", text[3], fixed = TRUE)
  text[4] <- sub("\tT\t0\t", "\tT\t0.02\t", text[4], fixed = TRUE)
  fp <- tempfile(fileext = ".psmtsv")
  writeLines(c(text, text[2]), fp)
  x <- read_metamorpheus(fp)
  expect_equal(unname(colSums(.test_expr_mat(x))), c(1, 0, 0, 2))
  expect_equal(sum(.test_expr_mat(read_metamorpheus(fp, q_value = 0.02))), 4)
  writeLines(text[c(1, 3)], fp)
  expect_error(read_metamorpheus(fp), "No passing")
})

test_that("O-Pair expands site-specific glycans and keeps uncertain totals", {
  df <- .read_metamorpheus_df(test_path("data", "metamorpheus-o.psmtsv"))[1:2, ]
  df$sample <- "run"
  df[[
    "Localized Glycans with Peptide Site Specific Probability"
  ]] <- "[24,H1N1,0.998][26,N1,1.000]"
  df$GlycanLocalizationLevel <- c("Level1", "Level2")
  df[["Plausible GlycanComposition"]] <- "H1N2"
  d <- .tidy_metamorpheus(df, FALSE)
  expect_equal(d$glycan_composition, c("H1N1", "N1", "H1N2"))
  expect_equal(d$protein_site, c(79L, 81L, NA_integer_))
})
