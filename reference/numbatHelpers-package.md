# numbatHelpers: work with numbat copy-number results and their Seurat objects

numbatHelpers sits between
[numbat](https://kharchenkolab.github.io/numbat/) runs on single-cell
RNA-seq of tumours and the Seurat objects of the same cells. It finds
and reads numbat output, names subclones by their copy-number changes
(`1q+`, `16q-`), stores those labels, draws numbat heatmaps and clone
trees, and runs differential expression between related clones. It was
written for the retinoblastoma study's targets pipeline
(`external_rb_scrnaseq_proj`), and most functions take file paths and
return file paths so they can be targets.

## Where to start

- [`vignette("getting-started", package = "numbatHelpers")`](https://whtns.github.io/numbatHelpers/articles/getting-started.md)
  walks through the main steps on the bundled example
  ([`numbatHelpers_example()`](https://whtns.github.io/numbatHelpers/reference/numbatHelpers_example.md)).

- The function index groups the functions by task
  ([`help(package = "numbatHelpers")`](https://whtns.github.io/numbatHelpers/reference),
  or the pkgdown reference page).

## Main steps and their functions

1.  **Find and read numbat output**:
    [`retrieve_numbat_rds_files()`](https://whtns.github.io/numbatHelpers/reference/retrieve_numbat_rds_files.md),
    [`numbatHelpers_example()`](https://whtns.github.io/numbatHelpers/reference/numbatHelpers_example.md),
    [`make_all_numbat_plots()`](https://whtns.github.io/numbatHelpers/reference/make_all_numbat_plots.md).

2.  **Name subclones by their SCNAs**:
    [`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md),
    [`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
    [`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md),
    [`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md),
    [`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
    [`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md).

3.  **Heatmaps and clone trees**:
    [`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md),
    [`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md),
    [`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md),
    [`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md).

4.  **Clone differential expression**:
    [`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md),
    [`find_diffex_bw_clones_for_each_cluster()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster.md),
    [`make_clone_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_clone_comparison.md).

5.  **Enrichment**:
    [`enrichment_analysis()`](https://whtns.github.io/numbatHelpers/reference/enrichment_analysis.md),
    [`enrich_by_cluster()`](https://whtns.github.io/numbatHelpers/reference/enrich_by_cluster.md).

6.  **Seurat QC, cell types and filtering**:
    [`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md),
    [`filter_cluster_save_seu()`](https://whtns.github.io/numbatHelpers/reference/filter_cluster_save_seu.md),
    [`annotate_celltype_m2()`](https://whtns.github.io/numbatHelpers/reference/annotate_celltype_m2.md).

## Conventions

- Sample ids are SRA accessions (`SRR...`/`SRX...`), parsed from file
  names, so keep the accession in every file name.

- `NA` as a path means "nothing to do for this sample". Most functions
  return `NA` for an `NA` input instead of failing, so one sample cannot
  stop a pipeline.

- Several functions read or write `batch_hashes.sqlite` in the working
  directory (argument `sqlite_path`), and write figures under
  `results/`.

## Deprecated functions

Functions in the "deprecated" family still work but warn when called
directly; each help page names its replacement.

## See also

Useful links:

- <https://github.com/whtns/numbatHelpers>

- <https://whtns.github.io/numbatHelpers/>

- Report bugs at <https://github.com/whtns/numbatHelpers/issues>

## Author

**Maintainer**: Kevin Stachelek <kevin.stachelek@gmail.com>
