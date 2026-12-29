# MassIVE MSV000096821 / PXD059632, search/PP_newsearch_glyc201.txt.
# Original nonblank records 1, 4, 7, 136, 162, 190, 1460 and 5653.
# https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?file=f.MSV000096821/search/PP_newsearch_glyc201.txt
test_that("Protein Prospector sums precursor intensities within each run", {
  fp <- test_path("data", "protein-prospector.txt")
  x <- read_protein_prospector(fp)
  expect_s4_class(x, "GlycoproteomicSE")
  expect_equal(dim(x), c(7, 3))
  expect_equal(colnames(x), c("lu114316", "lu114318", "lu114325"))
  v <- .test_var_info(x)
  mat <- .test_expr_mat(x)
  expect_equal(unname(mat[v$peptide == "NTSVEHTR", 1]), 62561 + 107664)
  expect_equal(sum(is.na(mat)), 14)
  expect_equal(sum(mat[, 3], na.rm = TRUE), 0)
  i <- which(v$peptide == "LIDNNKTEK")
  expect_equal(v$protein_site[i], 332L)
  expect_equal(
    as.character(v$glycan_composition[i]),
    "Hex(3)HexNAc(4)dHex(1)NeuAc(1)"
  )
  i <- which(v$peptide == "NYTADYDK")
  expect_equal(v$protein_group[i], "O75477;O94905")
  expect_equal(v$protein[i], "O75477")
  expect_equal(v$protein_site[i], 108L)
  expect_equal(sum(is.na(v$peptide_site)), 2)
  expect_true(all(is.na(v$protein_site[
    v$peptide %in% c("NATDNISK", "IATDPTIHTVPEGRPVNVCVGK")
  ])))
})

test_that("Protein Prospector requires one unambiguous record per scan", {
  orig <- readLines(test_path("data", "protein-prospector.txt"))
  fp <- tempfile(fileext = ".txt")
  writeLines(c(orig, orig[-1]), fp)
  expect_error(read_protein_prospector(fp), "one Protein Prospector")
  writeLines(sub("HexNAc2Hex4[*]@1", "HexNAc2Hex3*@1", orig), fp)
  expect_error(read_protein_prospector(fp), "starred modification")
  writeLines(sub("108,106", "108", orig), fp)
  expect_error(read_protein_prospector(fp), "one start")
  writeLines(sub("[*]@1$|[*]@1\\t", "*@99\t", orig), fp)
  expect_error(read_protein_prospector(fp), "outside")
  expect_error(.prospector_composition("HexNAc2Hex3Sulfate"), "Unsupported")
})
