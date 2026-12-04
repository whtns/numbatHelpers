# The package is attached with library() by running pipelines, so every export of
# 0.1.0 (commit 928132a) must stay exported with the same arguments and defaults.
# fixtures/api_0.1.0.rds holds name -> deparsed formals, taken from that commit.
test_that("no 0.1.0 export was removed or changed its arguments", {
  old <- readRDS(test_path("fixtures", "api_0.1.0.rds"))
  ns <- asNamespace("numbatHelpers")
  exports <- getNamespaceExports("numbatHelpers")
  expect_length(setdiff(names(old), exports), 0)
  now <- lapply(names(old), function(n) {
    f <- get(n, envir = ns)
    if (is.function(f)) paste(deparse(formals(f)), collapse = "") else class(f)[1]
  })
  names(now) <- names(old)
  changed <- names(old)[!mapply(identical, old, now)]
  expect_equal(changed, character(0))
})
