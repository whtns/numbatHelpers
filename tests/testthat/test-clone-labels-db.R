test_that("clone labels round-trip through SQLite", {
  f <- example_nb_file()
  names(f) <- "SRX0000001"
  simp <- list(SRX0000001 = compute_clone_simplifications(f))
  labels <- build_clone_labels(f, simp)
  expect_equal(sort(labels$clone_opt), 1:3)
  expect_equal(labels$scna[labels$GT_opt == ""], "")
  expect_true(all(nzchar(labels$scna[labels$GT_opt != ""])))
  expect_equal(sum(labels$n_cells), 60)

  db <- withr::local_tempfile(fileext = ".sqlite")
  h <- write_clone_labels_db(labels, yaml_md5 = "abc", sqlite_path = db)
  expect_type(h, "character")
  back <- read_clone_labels("SRX0000001", sqlite_path = db)
  expect_equal(back$scna[order(back$clone_opt)], labels$scna[order(labels$clone_opt)])
  expect_equal(unique(back$yaml_md5), "abc")
  expect_equal(nrow(read_clone_labels("SRX_other", sqlite_path = db)), 0)
})

test_that("read_clone_labels stops on a missing database without creating it", {
  db <- file.path(withr::local_tempdir(), "missing.sqlite")
  expect_error(read_clone_labels(sqlite_path = db), "SQLite database not found")
  expect_false(file.exists(db))
})

test_that("simplify_gt_col maps segment ids to labels", {
  key <- data.frame(seg = c("1b", "16a"), scna = c("1q+", "16q-"))
  expect_equal(simplify_gt_col("1b,16a", key), "1q+,16q-")
  expect_equal(simplify_gt_col("", key), "")
  expect_equal(simplify_gt_col("7a", key), "")
})
