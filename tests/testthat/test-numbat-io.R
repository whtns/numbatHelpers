test_that("the example directory is laid out like numbat output", {
  dir <- numbatHelpers_example()
  expect_true(dir.exists(dir))
  expect_true(file.exists(example_nb_file()))
  expect_error(numbatHelpers_example("nope.rds"), "No example file")
})

test_that("retrieve_numbat_rds_files finds results and names them by accession", {
  f <- retrieve_numbat_rds_files(numbatHelpers_example())
  expect_equal(names(f), "SRX0000001")
  expect_length(retrieve_numbat_rds_files(numbatHelpers_example(), kept_samples = "SRX0000001"), 1)
})

test_that("retrieve_numbat_rds_files warns when nothing is found and stops on a missing dir", {
  empty <- withr::local_tempdir()
  expect_warning(res <- retrieve_numbat_rds_files(empty), "No numbat results")
  expect_length(res, 0)
  expect_warning(retrieve_numbat_rds_files(numbatHelpers_example(), kept_samples = "SRX9"),
                 "requested samples")
  expect_error(retrieve_numbat_rds_files(file.path(empty, "missing")), "does not exist")
})

test_that("numbat_scna_table summarises the segments", {
  nb <- readRDS(example_nb_file())
  tab <- numbat_scna_table(nb)
  expect_s3_class(tab, "data.frame")
  expect_true(all(c("CHROM", "seg", "state", "arm", "cell_frac") %in% names(tab)))
  expect_false(any(tab$state == "neu"))
  expect_true(any(numbat_scna_table(nb, non_neutral_only = FALSE)$state == "neu"))
  expect_true(all(tab$cell_frac >= 0 & tab$cell_frac <= 1, na.rm = TRUE))
})

test_that("numbat_scna_table returns NULL for non-numbat input, warning for a path", {
  expect_null(numbat_scna_table(list()))
  expect_warning(res <- numbat_scna_table(example_nb_file()), "character string")
  expect_null(res)
})

test_that("compute_clone_simplifications labels arms from hg38 centromeres", {
  simp <- compute_clone_simplifications(example_nb_file())
  expect_type(simp, "list")
  expect_true(length(simp) > 0)
  expect_true(all(grepl("^[0-9]+(p|q)(\\+|-|cnloh)$", names(simp))))
  nb <- readRDS(example_nb_file())
  expect_true(all(unlist(simp) %in% nb$segs_consensus$seg))
  expect_error(compute_clone_simplifications("missing_numbat.rds"), "not found")
})
