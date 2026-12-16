test_that("count tables accept GENCODE headers and preserve versioned PAR IDs", {
  index <- mock_mpaqt_index(n_transcripts = 4)
  index$transcripts <- c("ENST00001.8|ENSG001", "ENST00002.4|ENSG002",
                         "ENST00001.8_PAR_Y|ENSG001_PAR_Y", "ENST00003.2")
  f <- tempfile(fileext = ".tsv")
  out <- test_temp_dir()
  on.exit(unlink(c(out, f), recursive = TRUE), add = TRUE)
  writeLines(c("id\tcount", "ENST00001.1_PAR_Y\t5", "ENST00002\t8.125",
               "ENST00001.2|another\t0.5"), f)
  z <- mpaqt_prepare_long_reads(index, bambu_counts = f, output_dir = out,
                                 sample_id = "example", verbose = FALSE)
  expect_identical(names(z$counts), index$transcripts)
  expect_equal(unname(z$counts), c(0.5, 8.125, 5, 0))
  expect_equal(z$sample_id, "example")
  expect_identical(readRDS(file.path(out, "mpaqt.long_read.rds")), z)
  writeLines(c("id\tA\tB", "ENST00002\t3\t5", "ENST00001\t2\t8"), f)
  expect_equal(unname(mpaqt_prepare_long_reads(index, bambu_counts = f, output_dir = out,
      sample_id = "B", verbose = FALSE)$counts), c(8, 5, 0, 0))
  expect_error(mpaqt_prepare_long_reads(index, bambu_counts = f, output_dir = out,
      sample_id = "C", verbose = FALSE), "No count column")
  writeLines(c("id\tcount", "ENST00002\t-1"), f)
  expect_error(mpaqt_prepare_long_reads(index, bambu_counts = f, output_dir = out,
      verbose = FALSE), "nonnegative")
})

test_that("unique exact transcript IDs win over partial IDs and collisions stop", {
  ids <- c("ENST1.2", "ENST1.3")
  expect_equal(match_lr_counts_to_index(c(ENST1.2 = 1, ENST1.3 = 5), ids),
               c(ENST1.2 = 1, ENST1.3 = 5))
  expect_error(match_lr_counts_to_index(c(ENST1 = 1), ids), "Ambiguous")
  expect_error(match_lr_counts_to_index(c(ENST1 = 1, ENST1.2 = 2), ids[1]), "Multiple")
  expect_error(match_lr_counts_to_index(c(ENST1 = 1, ENST1 = 2), ids), "unique")
  expect_error(match_lr_counts_to_index(c(ENST3 = 1), ids), "No transcript")
  expect_equal(unname(match_lr_counts_to_index(c(ENST1.2 = 1, ENST3 = 2), ids)), c(1,0))
})
