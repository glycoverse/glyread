# JPST001876 / PXD046226, Selection Results sheets (all columns).
# hAGP_Output-file_GRable.xlsx, records 1, 3, 8, 79, 81 and 90.
# HL-60_Output-file_GRable.xlsx, records 3676, 3921 and 3924.
# https://repository.jpostdb.org/entry/JPST001876
test_that("GRable distinguishes peak intensity and glycan composition from other duplicate headers", {
  fp <- test_path("data", "grable-agp.xlsx")
  expect_message(x <- read_grable(fp), "1 ambiguous")
  expect_s4_class(x, "GlycoproteomicSE")
  expect_equal(dim(x), c(2, 1))
  v <- .test_var_info(x)
  i <- which(v$protein == "P02763")
  expect_equal(unname(.test_expr_mat(x)[i, 1]), 27882882 + 213816)
  expect_equal(as.character(v$glycan_composition[i]), "Hex(5)HexNAc(4)NeuAc(2)")
  expect_equal(v$protein_site[i], 56L)
  expect_equal(v$peptide_site[i], 14L)
  expect_true(is.na(v$protein_site[-i]))
  expect_equal(v$site_annotations[-i], "207(NHS)/211(NAT)/")
  expect_equal(unname(.test_expr_mat(x)[-i, 1]), 454716)
})

test_that("GRable aligns files and counts shared accession peaks once", {
  a <- test_path("data", "grable-agp.xlsx")
  b <- test_path("data", "grable-hl.xlsx")
  x <- read_grable(c(agp = a, hl = b), sample_name_converter = toupper)
  expect_equal(dim(x), c(4, 2))
  expect_equal(colnames(x), c("AGP", "HL"))
  v <- .test_var_info(x)
  i <- which(v$protein == "P20138")
  expect_equal(v$protein_group[i], "P20138;P20138-2")
  expect_equal(as.character(v$glycan_composition[i]), "Hex(6)HexNAc(4)dHex(1)")
  expect_equal(unname(.test_expr_mat(x)[i, ]), c(NA_real_, 5220922))
  expect_equal(sum(.test_expr_mat(x)[, 2], na.rm = TRUE), 6787512 + 5220922)
  expect_error(read_grable(c(a, a)))
})

test_that("GRable rejects unexpected columns, partial counts and invalid sites", {
  a <- readxl::read_xlsx(
    test_path("data", "grable-hl.xlsx"),
    col_names = FALSE,
    col_types = "text",
    .name_repair = "unique_quiet"
  )
  header <- unlist(a[1, ], use.names = FALSE)
  expect_error(.tidy_grable(a[-1, ], rev(header)), "columns")
  a[[18]][2] <- "192(NSS)/"
  expect_error(.tidy_grable(a[-1, ], header), "glycosite")
  a[[27]][2] <- NA_character_
  expect_error(.tidy_grable(a[-1, ], header), "Incomplete")
})

test_that("GRable aligns shared and unique assignments before combining annotations", {
  src <- .read_grable_df(test_path("data", "grable-hl.xlsx"))
  pair <- src[src$protein %in% c("P20138", "P20138-2"), ]
  single <- pair[pair$protein == "P20138-2", ]
  extra <- single
  extra$peak <- "another peak"
  rows <- dplyr::bind_rows(
    dplyr::mutate(pair, sample = "a"),
    dplyr::mutate(single, sample = "b"),
    dplyr::mutate(extra, sample = "a")
  )
  out <- .grable_features(rows, c("a", "b"))
  expect_equal(dim(out$expr_mat), c(1, 2))
  expect_equal(unname(out$expr_mat[1, ]), c(2, 1) * 5220922)
  expect_equal(out$var_info$protein_group, "P20138;P20138-2")
  expect_equal(out$var_info$site_annotations, "113(NGS)/;113(NGS)/")
  rows$signal[2] <- 1
  expect_error(.grable_features(rows, c("a", "b")), "signals")
})
