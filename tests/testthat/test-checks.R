test_that(".check_file passes existing files and NA, stops on missing ones", {
  f <- example_nb_file()
  expect_invisible(.check_file(f))
  expect_silent(.check_file(NA_character_))
  expect_silent(.check_file(list(f)))
  expect_error(.check_file("no/such/file.rds", "numbat result"), "numbat result not found")
  expect_error(.check_file(NA_character_, allow_na = FALSE), "NA")
  expect_error(.check_file(character()), "empty")
  expect_error(.check_file(3), "file path")
})

test_that("error messages name the caller's argument", {
  f <- function(seu_path) .check_file(seu_path, "Seurat object")
  expect_error(f("missing.rds"), "seu_path")
})

test_that(".check_dir and .check_cols", {
  expect_silent(.check_dir(tempdir()))
  expect_error(.check_dir(file.path(tempdir(), "nope")), "does not exist")
  expect_error(.check_dir(c("a", "b")), "single directory")
  df <- data.frame(a = 1, b = 2)
  expect_silent(.check_cols(df, c("a", "b")))
  expect_error(.check_cols(df, c("a", "z")), "missing column")
  expect_error(.check_cols(list(a = 1), "a"), "data frame")
})

test_that(".check_seurat rejects non-Seurat input with a hint", {
  expect_error(.check_seurat("x.rds"), "readRDS")
})

test_that(".read_numbat reads paths and checks fields", {
  nb <- .read_numbat(example_nb_file(), c("segs_consensus", "clone_post"))
  expect_true(is.list(nb))
  expect_identical(.read_numbat(nb, "segs_consensus"), nb)
  expect_error(.read_numbat(example_nb_file(), "mut_graph"), "does not look like a numbat result")
  expect_error(.read_numbat("missing_numbat.rds"), "not found")
})
