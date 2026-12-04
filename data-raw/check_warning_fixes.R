# Behaviour checks for the issue #2 fixes. Run from the package root.
step <- function(x) cat("\n========", x, "========\n")

step("a. attachNamespace('numbat') exposes LazyData like library() did")
r <- callr::r(function() {
  suppressPackageStartupMessages(attachNamespace("numbat"))
  c(attached = "package:numbat" %in% search(),
    gaps = exists("gaps_hg38"), acen = exists("acen_hg38"))
})
print(r); stopifnot(all(r))

suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))

step("b. intersect inside the package is still GenomeInfoDb's")
ns_int <- get("intersect", envir = asNamespace("numbatHelpers"))
print(identical(ns_int, GenomeInfoDb::intersect)); stopifnot(identical(ns_int, GenomeInfoDb::intersect))

step("c. phase-by-SCNA plot draws with plot_type = 'cluster'")
set.seed(1)
m <- matrix(rpois(2000, 1), nrow = 20, dimnames = list(paste0("g", 1:20), paste0("c", 1:100)))
seu <- SeuratObject::CreateSeuratObject(m)
seu$scna <- sample(c("1q+", "1q+,16q-"), 100, TRUE)
seu$Phase <- sample(c("G1", "S", "G2M"), 100, TRUE)
p <- plot_phase_distribution_by_scna(seu, "SRXTEST")
invisible(ggplot2::ggplot_build(p))
cat("class:", class(p)[1], " title:", p$labels$title, "\n")
stopifnot(inherits(p, "ggplot"), identical(p$labels$title, "SRXTEST"))

cat("\nall warning-fix checks passed\n")
