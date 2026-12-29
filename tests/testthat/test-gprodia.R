# Original GproDIA aligned reports (Yang et al., IPX0002792000/PXD023980).
# https://download.iprox.cn/IPX0002792000/IPX0002792001/
# fissionyeast_aligned.tsv data rows 1:4, 217, 1680:1681 and
# serum_uis_aligned.tsv data rows 1:3, 53:54, 267. Only line endings changed.
test_that("GproDIA retains MS2 intensities, site pairs and modified precursors", {
  x <- read_gprodia(test_path("data", "gprodia-fissionyeast.tsv"))
  expect_s4_class(x, "GlycoproteomicSE")
  expect_equal(dim(x), c(2L, 4L))
  expect_equal(colnames(x), paste0("fissionyeast_NGP_DIA_", 1:4, ".mzML"))
  info <- .test_var_info(x)
  expect_equal(info$peptide, c("AANDSFLWGPYRPNLYVGIR", "FNLTDLECSR"))
  expect_equal(info$protein, c("O14255", "P0CU13"))
  expect_equal(info$protein_group[2], "P0CU13;Q9P7U4;P0CU12")
  expect_equal(info$protein_sites[2], "20;21;20")
  expect_equal(info$protein_site, c(39L, 20L))
  expect_equal(info$peptide_site, c(3L, 2L))
  expect_equal(info$modified_peptide[2], "FJLTDLEC[160]SR")
  expect_equal(as.character(info$glycan_composition)[1], "Hex(8)HexNAc(2)")
  expect_true(glyrepr::is_glycan_structure(info$glycan_structure))
  expect_equal(unname(.test_expr_mat(x)[1, 1:2]), c(1728090, 1471310))
  expect_true(all(is.na(.test_expr_mat(x)[2, 2:4])))
  .expect_reader_metadata(
    x,
    list(glycan_type = "N", quant_method = "label-free")
  )
})

test_that("GproDIA separates inferred topologies even without parsing", {
  fp <- test_path("data", "gprodia-serum_uis.tsv")
  x <- read_gprodia(
    fp,
    data.frame(sample = c("3", "1", "2")),
    sample_name_converter = function(x) sub(".*rep([0-9]+)[.]mzML", "\\1", x),
    parse_structure = FALSE
  )
  info <- .test_var_info(x)
  expect_equal(info$transition_group_id, c("20", "128", "128", "498"))
  expect_false("glycan_structure" %in% names(info))
  expect_false(info$glycan_topology[2] == info$glycan_topology[3])
  expect_equal(
    as.character(info$glycan_composition[1]),
    "Hex(5)HexNAc(4)NeuAc(2)"
  )
  expect_equal(unname(.test_expr_mat(x)[1, ]), c(1320360, 899848, 1441180))
  expect_equal(sum(!is.na(.test_expr_mat(x))), 6)
  expect_error(read_gprodia(fp, sample_name_converter = function(x) {
    rep("dup", length(x))
  }))
})

test_that("GproDIA rejects duplicate or malformed aligned records", {
  lines <- readLines(test_path("data", "gprodia-fissionyeast.tsv"))
  fp <- tempfile(fileext = ".tsv")
  writeLines(lines[c(1, 2, 2)], fp)
  expect_error(read_gprodia(fp), "single measurement")
  writeLines(lines[c(1, 7, 8)], fp)
  expect_error(read_gprodia(fp), "No features")
  writeLines(sub("H(8)N(2)", "H(8)Z(2)", lines, fixed = TRUE), fp)
  expect_error(read_gprodia(fp), "composition")
  writeLines(sub("20/21/20", "20", lines, fixed = TRUE), fp)
  expect_error(read_gprodia(fp), "protein site")
})
