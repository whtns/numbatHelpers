# Argument checks for the main entry points.
#
# Rule: a check only fires where the function would already have failed, and turns
# an obscure downstream error ("cannot open compressed file 'NA'", "$ operator is
# invalid for atomic vectors", "subscript out of bounds") into a message that says
# what was wrong and what to do. Where a function used to return an empty or NA
# result silently, the checks warn instead of stopping, so running pipelines keep
# their behaviour. NA paths are left alone: in this package NA means "nothing to do
# for this sample" (see R/path_guards.R).

#' Check that a path names an existing file
#'
#' @param path Path to check. `NA` passes unless `allow_na = FALSE`.
#' @param what What the file is, for the message (e.g. "numbat result").
#' @param arg Argument name, for the message.
#' @param allow_na Let `NA` through (the package's "skip this sample" value).
#' @return `path`, invisibly.
#' @keywords internal
#' @noRd
.check_file <- function(path, what = "file", arg = rlang::caller_arg(path),
                        allow_na = TRUE, call = rlang::caller_env()) {
  if (is.list(path)) path <- unlist(path, use.names = FALSE)
  if (!is.character(path) && !(allow_na && length(path) == 1 && is.na(path))) {
    cli::cli_abort(c("{.arg {arg}} must be a file path (character), not {.obj_type_friendly {path}}."),
                   call = call)
  }
  if (length(path) == 0) {
    cli::cli_abort("{.arg {arg}} is empty; expected a path to a {what}.", call = call)
  }
  p <- path[!is.na(path)]
  if (!allow_na && length(p) < length(path)) {
    cli::cli_abort("{.arg {arg}} is {.val NA}; expected a path to a {what}.", call = call)
  }
  gone <- p[!file.exists(p)]
  if (length(gone)) {
    cli::cli_abort(c(
      "{.arg {arg}}: {what} not found.",
      "x" = "{.file {utils::head(gone, 3)}}{if (length(gone) > 3) ' ...' else ''}",
      "i" = "Working directory: {.path {getwd()}}. Relative paths are read from there."
    ), call = call)
  }
  invisible(path)
}

#' Check that a path names an existing directory
#' @keywords internal
#' @noRd
.check_dir <- function(path, what = "directory", arg = rlang::caller_arg(path),
                       call = rlang::caller_env()) {
  if (!is.character(path) || length(path) != 1 || is.na(path)) {
    cli::cli_abort("{.arg {arg}} must be a single directory path.", call = call)
  }
  if (!dir.exists(path)) {
    cli::cli_abort(c(
      "{.arg {arg}}: {what} {.path {path}} does not exist.",
      "i" = "Working directory: {.path {getwd()}}. Relative paths are read from there."
    ), call = call)
  }
  invisible(path)
}

#' Check that an object is a Seurat object
#' @keywords internal
#' @noRd
.check_seurat <- function(x, arg = rlang::caller_arg(x), call = rlang::caller_env()) {
  if (!inherits(x, "Seurat")) {
    cli::cli_abort(c(
      "{.arg {arg}} must be a Seurat object, not {.obj_type_friendly {x}}.",
      "i" = "If you have a path, read it first with {.code readRDS()}."
    ), call = call)
  }
  invisible(x)
}

#' Check that a data frame has the required columns
#' @keywords internal
#' @noRd
.check_cols <- function(df, cols, what = "table", arg = rlang::caller_arg(df),
                        call = rlang::caller_env()) {
  if (!is.data.frame(df)) {
    cli::cli_abort("{.arg {arg}} must be a data frame ({what}), not {.obj_type_friendly {df}}.",
                   call = call)
  }
  miss <- setdiff(cols, colnames(df))
  if (length(miss)) {
    cli::cli_abort(c(
      "{.arg {arg}} ({what}) is missing column{?s} {.field {miss}}.",
      "i" = "Columns present: {.field {utils::head(colnames(df), 12)}}."
    ), call = call)
  }
  invisible(df)
}

#' Read a numbat result and check it has the pieces a caller needs
#'
#' @param x A path to a `*_numbat.rds` or an already-loaded numbat object.
#' @param fields numbat fields the caller uses (e.g. `"segs_consensus"`).
#' @return The numbat object.
#' @keywords internal
#' @noRd
.read_numbat <- function(x, fields = character(), arg = rlang::caller_arg(x),
                         call = rlang::caller_env()) {
  if (is.character(x)) {
    .check_file(x, "numbat result", arg = arg, allow_na = FALSE, call = call)
    x <- readRDS(x)
  }
  have <- tryCatch(names(x), error = function(e) character())
  if (inherits(x, "R6")) have <- ls(x)
  miss <- setdiff(fields, have)
  if (length(miss)) {
    cli::cli_abort(c(
      "{.arg {arg}} does not look like a numbat result: no {.field {miss}}.",
      "i" = "Expected the object saved by {.code numbat::Numbat$new()} (a {.file *_numbat.rds})."
    ), call = call)
  }
  x
}
