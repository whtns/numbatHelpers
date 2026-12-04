test_that(".drop_missing_paths drops NA, empty and absent paths", {
  f <- example_nb_file()
  expect_equal(.drop_missing_paths(list(f, NA, "", "nope.rds")), f)
  expect_equal(.drop_missing_paths(NULL), character(0))
})

test_that(".seu_sample_id keeps branch suffixes and strips object types", {
  expect_equal(.seu_sample_id("x/SRX10264523_branch_5_filtered_seu.rds"), "SRX10264523_branch_5")
  expect_equal(.seu_sample_id("SRX10031194_hypoxia_low_seu.rds"), "SRX10031194")
  expect_equal(.seu_sample_id("SRX10031194_seu.rds"), "SRX10031194")
})

test_that("paper_integrated_path explains a wrong count", {
  expect_equal(paper_integrated_path(c("a/paperint_1q.rds", "a/SRX1_x.rds")), "a/paperint_1q.rds")
  expect_error(paper_integrated_path(c("a/SRX1_x.rds")), "found 0")
})
