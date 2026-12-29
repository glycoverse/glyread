# Xiao & Tian (2019), PRIDE PXD012424. TR1_LF.txt records 1-5 and 1366.
# Removed the final two unnamed columns and the local path prefix.
# https://www.ebi.ac.uk/pride/archive/projects/PXD012424
test_that("GPSeeker reads target matches by dataset and rank", {
  fp <- test_path("data", "gpseeker.txt")
  x <- read_gpseeker(fp)
  expect_s4_class(x, "GlycoproteomicSE")
  expect_equal(dim(x), c(4, 2))
  expect_equal(.test_metadata(x)$quant_method, "identification")
  expect_equal(unname(colSums(.test_expr_mat(x))), c(3, 1))
  expect_match(colnames(x)[1], "^LO2_GP_C18_tr1_f1")
  v <- .test_var_info(x)
  expect_equal(v$protein_site, c(443L, 84L, 713L, 479L))
  expect_equal(v$peptide_site, c(15L, 7L, 3L, 6L))
  expect_equal(v$protein[1], "O14773")
  expect_equal(as.character(v$glycan_composition[1]), "Hex(3)HexNAc(2)dHex(1)")
  x2 <- read_gpseeker(fp, top_n = 2)
  v2 <- .test_var_info(x2)
  expect_equal(nrow(x2), 5L)
  expect_equal(length(unique(v2$glycan_linkage[v2$protein_site == 713])), 2)
})

test_that("GPSeeker validates sites, compositions and forward database markers", {
  fp <- test_path("data", "gpseeker.txt")
  df <- .read_gpseeker_df(fp)
  df$Composition[1] <- "N2H3F1S0X1"
  expect_error(.tidy_gpseeker(df), "composition")
  df$GlycoSite[1] <- 442L
  expect_error(.tidy_gpseeker(df), "coordinates")
  lines <- readLines(fp)
  other <- tempfile(fileext = ".txt")
  writeLines(sub("gp_mc1", "gp_reverse", lines), other)
  expect_error(read_gpseeker(other), "forward")
  expect_error(read_gpseeker(fp, top_n = 0))
  expect_error(read_gpseeker(fp, sample_name_converter = function(x) {
    rep("a", length(x))
  }))
})

test_that("GPSeeker ignores the original unnamed diagnostic columns", {
  original <- test_path("data", "gpseeker.txt")
  lines <- readLines(original)
  lines <- paste0(lines, "\t", c("", rep("0", length(lines) - 1L)), "\t")
  fp <- tempfile(fileext = ".txt")
  writeLines(lines, fp)
  expect_equal(
    .read_gpseeker_df(fp),
    .read_gpseeker_df(original),
    ignore_attr = TRUE
  )
})
