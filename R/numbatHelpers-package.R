#' numbatHelpers: work with numbat copy-number results and their Seurat objects
#'
#' numbatHelpers sits between [numbat](https://kharchenkolab.github.io/numbat/) runs on
#' single-cell RNA-seq of tumours and the Seurat objects of the same cells. It finds
#' and reads numbat output, names subclones by their copy-number changes (`1q+`,
#' `16q-`), stores those labels, draws numbat heatmaps and clone trees, and runs
#' differential expression between related clones. It was written for the
#' retinoblastoma study's targets pipeline (`external_rb_scrnaseq_proj`), and most
#' functions take file paths and return file paths so they can be targets.
#'
#' @section Where to start:
#' * `vignette("getting-started", package = "numbatHelpers")` walks through the
#'   main steps on the bundled example ([numbatHelpers_example()]).
#' * The function index groups the functions by task (`help(package = "numbatHelpers")`,
#'   or the pkgdown reference page).
#'
#' @section Main steps and their functions:
#' 1. **Find and read numbat output**: [retrieve_numbat_rds_files()],
#'    [numbatHelpers_example()], [make_all_numbat_plots()].
#' 2. **Name subclones by their SCNAs**: [numbat_scna_table()],
#'    [compute_clone_simplifications()], [build_clone_labels()],
#'    [write_clone_labels_db()], [read_clone_labels()], [add_scna_labels()].
#' 3. **Heatmaps and clone trees**: [make_numbat_heatmaps()], [plot_clone_tree()],
#'    [save_clone_tree_from_path()], [plot_seu_marker_heatmap()].
#' 4. **Clone differential expression**: [find_diffex_clones()],
#'    [find_diffex_bw_clones_for_each_cluster()], [make_clone_comparison()].
#' 5. **Enrichment**: [enrichment_analysis()], [enrich_by_cluster()].
#' 6. **Seurat QC, cell types and filtering**: [filter_sample_qc()],
#'    [filter_cluster_save_seu()], [annotate_celltype_m2()].
#'
#' @section Conventions:
#' * Sample ids are SRA accessions (`SRR...`/`SRX...`), parsed from file names, so
#'   keep the accession in every file name.
#' * `NA` as a path means "nothing to do for this sample". Most functions return
#'   `NA` for an `NA` input instead of failing, so one sample cannot stop a
#'   pipeline.
#' * Several functions read or write `batch_hashes.sqlite` in the working
#'   directory (argument `sqlite_path`), and write figures under `results/`.
#'
#' @section Deprecated functions:
#' Functions in the "deprecated" family still work but warn when called directly;
#' each help page names its replacement.
#'
#' @keywords internal
"_PACKAGE"
