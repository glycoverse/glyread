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
