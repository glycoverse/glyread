# Center for Proteomics and Metabolomics, GlycoDash publication data.
# mabs/mabs_batch1_summary_lacytools.txt and beat/beat_summary_pl1-3_lacytools.txt
# First two spectra, first two analytes and last analyte from each charge.
# https://github.com/Center-for-Proteomics-and-Metabolomics/GlycoDash/tree/140ee8869a694b9b67fb2fbc6a69b8d94332665f/inst/extdata/publication_data
test_that("LaCyTools 2 reads absolute intensities separately for each charge", {
  x <- read_lacytools(test_path("data", "lacytools-2.txt"))
  expect_s4_class(x, "GlycoproteomicSE")
  expect_equal(dim(x), c(6L, 2L))
  v <- .test_var_info(x)
  expect_equal(v$charge, rep(2:3, each = 3))
  expect_equal(unique(v$target), "IgGI1")
  expect_equal(v$protein, v$target)
  expect_true(all(is.na(v$protein_site)))
  expect_equal(
    as.character(v$glycan_composition[3]),
    "Hex(5)HexNAc(4)dHex(1)NeuAc(2)"
  )
  expect_equal(
    unname(.test_expr_mat(x)[c(1, 4), 1]),
    c(418984.8423, 279339.6215)
  )
})

test_that("LaCyTools 1 reads an explicit target map", {
  fp <- test_path("data", "lacytools-1.txt")
  map <- data.frame(target = "IgGI1", protein = "P01857", protein_site = 180L)
  x <- read_lacytools(fp, targets = map, sample_name_converter = function(x) {
    c("A", "B")
  })
  expect_equal(
    unname(.test_expr_mat(x)[c(1, 4), 2]),
    c(43827.25093, 107263.9332)
  )
  expect_equal(colnames(x), c("A", "B"))
  expect_equal(unique(.test_var_info(x)$protein), "P01857")
  expect_equal(unique(.test_var_info(x)$protein_site), 180L)
  expect_error(read_lacytools(fp, targets = rbind(map, map)))
  map$target <- "other"
  expect_error(read_lacytools(fp, targets = map), "mapping")
})

test_that("LaCyTools aligns samples across blocks and validates section headers", {
  text <- readLines(test_path("data", "lacytools-2.txt"))
  fp <- tempfile(fileext = ".txt")
  i <- grep("[.]raw", text, fixed = FALSE)
  text[i[3:4]] <- text[i[4:3]]
  writeLines(text, fp)
  expect_equal(unname(.test_expr_mat(read_lacytools(fp))[4, 1]), 279339.6215)
  writeLines(sub("Absolute Intensity", "Relative Intensity", text), fp)
  expect_error(read_lacytools(fp), "section per charge")
  writeLines(sub("Exact mass", "unknown", text), fp)
  expect_error(read_lacytools(fp), "mass annotation")
  text[i[3]] <- sub("raw", "other", text[i[3]])
  writeLines(text, fp)
  expect_error(read_lacytools(fp), "Different samples")
  expect_error(.lacytools_targets("H3N4F1", NULL), "peptide block")
})
