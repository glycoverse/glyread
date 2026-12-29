# SimGlycan testfile/GGpReport4.5.csv and GGpReport4.5_2.csv, excerpted
# with trailing tab padding removed. Data rows 1, 2, 119, 146 and 1-6, 22.
# https://github.com/GritsToolbox/org.grits.toolbox.simglycan/tree/ea491dfc2087baf1cf7a51ebcd3f90b822488e5f/testfile
# Restore the report's empty trailing columns on each record.
.sim_sample <- function(type) {
  lines <- readLines(test_path("data", paste0("simglycan-", type, ".csv")))
  width <- stringr::str_count(lines[2], "\t") + 1L
  lines[-1] <- paste0(
    lines[-1],
    strrep("\t", width - stringr::str_count(lines[-1], "\t"))
  )
  fp <- tempfile(fileext = ".csv")
  writeLines(lines, fp)
  fp
}

test_that("SimGlycan reads glycan IDs, retains ties and filters by rank", {
  fp <- .sim_sample("n")
  x <- read_simglycan(fp)
  expect_s4_class(x, "GlycomicSE")
  expect_equal(dim(x), c(4, 1))
  expect_equal(colnames(x), "MP-hStem2012frag8-2_120503120725")
  expect_equal(.test_metadata(x)$quant_method, "identification")
  v <- .test_var_info(x)
  expect_equal(v$glycan_id, c("GOG393", "GOG16", "GOG975", "GOG69"))
  expect_equal(as.character(v$glycan_composition[1]), "Hex(7)HexNAc(8)")
  expect_equal(v$glycan_sequence[3], v$glycan_sequence[4])
  x3 <- read_simglycan(fp, max_rank = 3L)
  expect_equal(nrow(x3), 7L)
  expect_match(as.character(.test_var_info(x3)$glycan_composition[7]), "Kdn")
  expect_error(read_simglycan(fp, glycan_type = "O-GalNAc"), "Inconsistent")
})

test_that("SimGlycan handles missing intensities, repeated hits and no-hit scans", {
  fp <- .sim_sample("o")
  x <- read_simglycan(fp)
  expect_equal(.test_metadata(x)$glycan_type, "O-GalNAc")
  expect_equal(dim(x), c(2, 1))
  expect_equal(sum(.test_expr_mat(x)), 2)
  expect_equal(
    as.character(.test_var_info(x)$glycan_composition[1]),
    "Hex(1)HexNAc(1)NeuAc(2)"
  )
  expect_error(
    read_simglycan(c(fp, .sim_sample("n"))),
    "single"
  )
  expect_error(.simglycan_composition("(Gal)1 (Other)2"), "Unsupported")
})

# SimGlycan 5.60 SEARCH workbooks from PRIDE PXD012459. The excerpts retain
# both header rows and the following original Excel rows (cell values only).
# LCMglycan1A.xls: 3, 6, 8, 36, 37, 49, 135, 169, 319, 436, 475, 681, 1566
# 2C.xls: 3, 12, 16, 18, 25, 293. 3C.xls: 4, 5 (no matches in this excerpt).
.sim_xls <- function(run) {
  test_path("data", paste0("simglycan-560-", run, ".xls"))
}

test_that("SimGlycan XLS aligns distinct candidates by acquisition", {
  files <- .sim_xls(c("1a", "2c", "3c"))
  expect_warning(x <- read_simglycan(files), "unsupported components")
  expect_s4_class(x, "GlycomicSE")
  expect_equal(dim(x), c(15, 3))
  expect_equal(
    colnames(x),
    paste0("qe3_2018Jan31_GrysLake_P17194_", c("1A", "2C", "3C"))
  )
  .expect_reader_metadata(
    x,
    list(glycan_type = "others", quant_method = "identification")
  )
  a <- .test_expr_mat(x)
  v <- .test_var_info(x)
  expect_equal(unname(colSums(a)), c(11, 5, 0))
  expect_true(all(a %in% 0:1))
  expect_equal(unname(a[v$glycan_id == "SGI00939", ]), c(1, 1, 0))
  expect_equal(
    v$glycan_id[v$composition == "(Gal)2 (GlcNAc)4 (Man)3"],
    c("SGI00773", "SGI01657")
  )
  expect_true(all(is.na(v$glycan_sequence)))
  expect_equal(v$molecular_formula[v$glycan_id == "SGI00939"], "C22H38O16N2")
})

test_that("SimGlycan XLS retains original components and separates attachments", {
  expect_warning(x <- read_simglycan(.sim_xls("1a")), "unsupported components")
  v <- .test_var_info(x)
  parsed <- as.character(v$glycan_composition)
  expect_equal(
    parsed[1:3],
    c("Hex(1)HexNAc(2)", "Pen(8)", "Hex(4)HexNAc(2)dHex(2)")
  )
  expect_equal(
    v$aglycone[!is.na(v$aglycone)],
    c("Cer", "Asn", "Ser/Thr", "PP-Dol")
  )
  expect_equal(parsed[v$glycan_id == "SGI00212"], "Hex(4)HexNAc(4)")
  expect_equal(parsed[v$glycan_id == "SGI04534"], "Hex(8)HexNAc(2)")
  expect_equal(parsed[v$glycan_id == "SGI07690"], "HexA(2)Pen(3)Me(2)")
  expect_equal(parsed[v$glycan_id == "SG06831"], "Hex(5)HexNAc(1)Kdo(2)")
  missing <- is.na(v$glycan_composition)
  expect_equal(v$composition[missing], "(NFo)5 (Rha)5")
  expect_equal(unname(.test_expr_mat(x)[missing, ]), 1)
})

test_that("SimGlycan XLS honours supplied sample and class information", {
  files <- .sim_xls(c("2c", "3c"))
  info <- data.frame(sample = c("3C", "2C"), batch = c("B", "A"))
  x <- read_simglycan(
    files,
    info,
    glycan_type = "N",
    sample_name_converter = \(s) sub(".*_", "", s)
  )
  expect_equal(colnames(x), info$sample)
  expect_equal(as.character(.test_sample_info(x)$batch), info$batch)
  expect_equal(unname(colSums(.test_expr_mat(x))), c(0, 5))
  expect_equal(.test_metadata(x)$glycan_type, "N")
  expect_equal(
    as.character(.test_var_info(x)$glycan_composition[1]),
    "Hex(5)HexN(1)dHex(1)Pen(2)PEtn(2)"
  )
  expect_error(read_simglycan(files, sample_name_converter = \(s) {
    rep("same", length(s))
  }))
})

test_that("SimGlycan distinguishes unranked and ranked reports", {
  fp <- .sim_xls("2c")
  expect_error(read_simglycan(fp, max_rank = 1L), "max_rank")
  expect_error(read_simglycan(c(fp, .sim_sample("n"))), "separately")
  expect_error(read_simglycan(.sim_xls("3c")), "No passing")
  expect_error(.simglycan_composition("(Gal)1?", TRUE), "Unsupported")
  expect_error(.simglycan_composition("(Gal)0", TRUE), "Invalid")
})
