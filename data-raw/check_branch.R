# Run by check.sbatch from the package root (the docs-usability worktree).
# args: <path to a pristine checkout of main>
args <- commandArgs(TRUE)
main_dir <- args[[1]]
step <- function(x) cat("\n========", x, "========\n")

step("1. API snapshot of main (0.1.0)")
if (!file.exists("tests/testthat/fixtures/api_0.1.0.rds")) {
  pkgload::load_all(main_dir, export_all = FALSE, quiet = TRUE, helpers = FALSE)
  ns <- asNamespace("numbatHelpers")
  ex <- sort(getNamespaceExports("numbatHelpers"))
  api <- lapply(ex, function(n) {
    f <- get(n, envir = ns)
    if (is.function(f)) paste(deparse(formals(f)), collapse = "") else class(f)[1]
  })
  names(api) <- ex
  saveRDS(api, "tests/testthat/fixtures/api_0.1.0.rds")
  cat(length(api), "exports snapshotted\n")
  pkgload::unload("numbatHelpers")
}

step("2. roxygen (Rd only; NAMESPACE is hand-written)")
withCallingHandlers(
  roxygen2::roxygenise(".", roclets = "rd"),
  warning = function(w) { cat("ROXYGEN WARNING:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") }
)

step("3. every export has a help page")
ns_lines <- readLines("NAMESPACE")
exports <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", ns_lines, value = TRUE))
aliases <- unlist(lapply(list.files("man", "\\.Rd$", full.names = TRUE), function(f) {
  rd <- readLines(f, warn = FALSE)
  sub("^\\\\alias\\{(.*)\\}$", "\\1", grep("^\\\\alias\\{", rd, value = TRUE))
}))
undoc <- setdiff(exports, aliases)
cat(length(exports), "exports,", length(undoc), "without a help page\n")
if (length(undoc)) print(undoc)
placeholder <- grep("Perform .* operation|Function result", unlist(lapply(list.files("man", full.names = TRUE), readLines)), value = TRUE)
cat(length(placeholder), "placeholder lines left in man/\n")

step("4. consumer smoke test: names used by external_rb_scrnaseq_proj")
pkgload::load_all(".", export_all = FALSE, quiet = TRUE, helpers = FALSE)
used <- readLines("data-raw/consumer_exports.txt")
miss <- setdiff(used, getNamespaceExports("numbatHelpers"))
cat(length(used), "names used,", length(miss), "missing\n"); if (length(miss)) print(miss)
pkgload::unload("numbatHelpers")

step("5. tests")
res <- as.data.frame(devtools::test(".", reporter = "summary", stop_on_failure = FALSE))
cat("tests:", sum(res$nb), "expectations,", sum(res$failed), "failed,", sum(res$error), "errored,",
    sum(res$skipped), "skipped\n")
