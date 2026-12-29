# Glycopeptides, Joshua Klein, Joseph Zaia and Luis Carvalho, CC BY 4.0.
# https://doi.org/10.6084/m9.figshare.24578857.v1
# pxd9654_base.zip, HCC_2.glycopeptides.csv (records 1,3,14-16,85-88,687).
# Glycans, GlycReSoft 0.4.24 glycan LC-MS export of the official AGP test
# experiment, records 1-3 and 24, including one unidentified chromatogram.
# https://github.com/mobiusklein/glycresoft/tree/feabf2477c26fca59ed3f9f96bee579822648af0/tests
test_that("GlycReSoft counts each identification group once and maps zero-based starts", {
  fp <- test_path("data", "glycresoft-peptide.csv")
  expect_message(x <- read_glycresoft(fp), "ambiguous")
  expect_s4_class(x, "GlycoproteomicSE")
  expect_equal(colnames(x), "20160301_Serum_SA_glycopeptide_HCC_2")
  expect_equal(nrow(x), 4L)
  v <- .test_var_info(x)
  i <- which(v$protein == "P01859")
  expect_equal(v$peptide[i], "EEQFNSTFR")
  expect_equal(v$peptide_site[i], 5L)
  expect_equal(v$protein_site[i], 176L)
  expect_equal(as.character(v$glycan_composition[i]), "Hex(3)HexNAc(4)dHex(1)")
  expect_equal(v$protein_site[v$protein == "Q8NGR4"], 5L)
  j <- which(v$protein == "P02763")
  expect_equal(v$protein_group[j], "P02763;P19652")
  expect_equal(v$protein_sites[j], "56;56")
  expect_equal(unname(.test_expr_mat(x)[j, 1]), 40442842903.53125)
  expect_true(is.na(.test_expr_mat(x)[v$protein == "P01877", 1]))
  expect_equal(nrow(read_glycresoft(fp, q_value = .02)), 5L)
  expect_error(read_glycresoft(fp, q_value = 0), "No features")
  expect_error(read_glycresoft(fp, glycan_type = "O-GalNAc"), "N-glycopeptide")
})

test_that("GlycReSoft glycan exports skip unidentified chromatograms", {
  fp <- test_path("data", "glycresoft-glycan.csv")
  x <- read_glycresoft(c(a = fp, b = fp), sample_name_converter = toupper)
  expect_s4_class(x, "GlycomicSE")
  expect_equal(dim(x), c(3, 2))
  expect_equal(colnames(x), c("A", "B"))
  expect_equal(
    sum(.test_expr_mat(x)[, 1]),
    117064.92065429688 + 17348972.491455078 + 407572.0810546875
  )
  expect_equal(.test_expr_mat(x)[, 1], .test_expr_mat(x)[, 2])
  expect_error(
    read_glycresoft(c(fp, test_path("data", "glycresoft-peptide.csv"))),
    "mix"
  )
  df <- .read_glycresoft_df(fp)
  df$used_as_mass_shift[1] <- "other"
  df$ambiguous_with[2] <- "possible"
  expect_equal(nrow(.glycresoft_glycans(df)), 1L)
})

test_that("GlycReSoft validates ambiguous groups, sites and complete compositions", {
  df <- .read_glycresoft_df(test_path("data", "glycresoft-peptide.csv"))[3:4, ]
  df$total_signal[1] <- 1
  path <- tempfile(fileext = ".csv")
  readr::write_csv(df, path, na = "")
  expect_error(read_glycresoft(path), "signals")
  df$peptide_end[1] <- "500"
  expect_error(.glycresoft_peptides(df, .01), "interval")
  expect_equal(.glycresoft_composition("{Fuc:1; Hex:6; Neu5Gc:1}"), "H6F1G1")
  expect_error(.glycresoft_composition("{Hex:1; Unknown:3}"), "composition")
  expect_error(.glycresoft_composition("{Hex:1; Hex:3}"), "composition")
})

test_that("GlycReSoft aligns a peptide even when a shared mapping is missing", {
  source <- .read_glycresoft_df(test_path("data", "glycresoft-peptide.csv"))
  shared <- source[3:4, ]
  single <- source[3, ]
  a <- tempfile(fileext = ".csv")
  b <- tempfile(fileext = ".csv")
  c_file <- tempfile(fileext = ".csv")
  extra <- single
  extra$group_id <- "99"
  readr::write_csv(dplyr::bind_rows(shared, extra), a, na = "")
  readr::write_csv(single, b, na = "")
  readr::write_csv(source[4, ], c_file, na = "")
  x <- read_glycresoft(c(a = a, b = b, c = c_file))
  expect_equal(dim(x), c(1L, 3L))
  expect_equal(unname(.test_expr_mat(x)[1, ]), c(2, 1, 1) * single$total_signal)
  expect_equal(.test_var_info(x)$protein_group, "P02763;P19652")
  expect_equal(.test_var_info(x)$protein_sites, "56;56")
  expect_equal(.test_var_info(x)$protein, "P02763")
  # Without the shared assignment there is no evidence linking these sites.
  expect_equal(nrow(read_glycresoft(c(b = b, c = c_file))), 2L)
  # The same accession alone is insufficient when the mapped site differs.
  single$peptide_start <- "71"
  single$peptide_end <- "77"
  readr::write_csv(single, b, na = "")
  separate <- read_glycresoft(c(a = a, b = b, c = c_file))
  expect_equal(sort(.test_var_info(separate)$protein_site), c(56L, 76L))
  expect_false("mapping_set" %in% names(.test_var_info(separate)))
})
