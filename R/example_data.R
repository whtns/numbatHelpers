#' Paths to the bundled example numbat output
#'
#' The package ships a small numbat result for one made-up sample, `SRX0000001`.
#' It holds 60 cells and 27 segments from numbat's TNBC1 example data, with three
#' clones: diploid, and two aneuploid clones that differ at segment `16b`. It is a
#' plain list with `segs_consensus`, `joint_post` and `clone_post`, which is enough
#' for the table and label functions. Plotting functions that call numbat's own
#' methods need a real numbat run. `data-raw/make_example.R` in the source package
#' shows how the file was made.
#'
#' @param file Name of a file inside the example directory. If `NULL` (the default),
#'   the directory itself is returned, laid out like a numbat output directory
#'   (`<dir>/SRX0000001/SRX0000001_numbat.rds`).
#' @return A path.
#' @family numbat I/O
#' @export
#' @examples
#' numbat_dir <- numbatHelpers_example()
#' retrieve_numbat_rds_files(numbat_dir)
#'
#' nb <- readRDS(numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds"))
#' names(nb)
#' table(nb$clone_post$clone_opt)
numbatHelpers_example <- function(file = NULL) {
  dir <- system.file("extdata", "numbat", package = "numbatHelpers", mustWork = TRUE)
  if (is.null(file)) return(dir)
  path <- file.path(dir, file)
  if (!file.exists(path)) {
    have <- list.files(dir, recursive = TRUE)
    cli::cli_abort(c("No example file {.file {file}}.", "i" = "Available: {.file {have}}."))
  }
  path
}
