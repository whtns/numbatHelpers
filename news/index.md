# Changelog

## numbatHelpers (development version)

- New article
  [`vignette("plotting")`](https://whtns.github.io/numbatHelpers/articles/plotting.md)
  draws the SCNA map, the segment table, the per-cell posteriors and the
  clone sizes from the bundled example, and lists the plots that need
  real data.
- [`plot_numbat_scna_map()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_scna_map.md),
  [`plot_numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_scna_table.md)
  and
  [`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md)
  have runnable examples, so their reference pages show the figure.
- The README shows an example SCNA map.

## numbatHelpers 0.1.1

Documentation and usability. No export was removed, renamed or given
different arguments or defaults (checked by
`tests/testthat/test-api-stability.R`).

### Documentation

- Every exported function has a help page. 70 were missing one, and
  about 80 had auto-generated placeholder titles (“Perform x
  operation”); these are rewritten. Stale `@param` entries now match the
  arguments. Roxygen blocks written for inner helper functions were
  merging into their parent’s help page; they are now plain comments.
- Functions are grouped into families (`@family`), linked from each help
  page and used for the pkgdown reference index.
- New README, package help page
  ([`?numbatHelpers`](https://whtns.github.io/numbatHelpers/reference/numbatHelpers-package.md)),
  and vignette
  [`vignette("getting-started")`](https://whtns.github.io/numbatHelpers/articles/getting-started.md).
- New
  [`numbatHelpers_example()`](https://whtns.github.io/numbatHelpers/reference/numbatHelpers_example.md):
  a small bundled numbat result (60 cells, 3 clones) for examples, the
  vignette and tests.
- Runnable examples for the core functions, and `\dontrun` examples
  showing the call shape for the Seurat-dependent ones.
- pkgdown configuration (`_pkgdown.yml`); the site builds locally into
  `docs/`.

### Clearer errors

These functions now check their inputs and say what is wrong. They stop
only where they already failed before, but with a clearer message:
[`retrieve_numbat_rds_files()`](https://whtns.github.io/numbatHelpers/reference/retrieve_numbat_rds_files.md),
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md),
[`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md),
[`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md),
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
[`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md),
[`find_diffex_bw_clones_for_each_cluster()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster.md),
[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
[`paper_integrated_path()`](https://whtns.github.io/numbatHelpers/reference/paper_integrated_path.md).

New warnings where a result used to be silently empty: \*
[`retrieve_numbat_rds_files()`](https://whtns.github.io/numbatHelpers/reference/retrieve_numbat_rds_files.md)
warns when it finds no numbat results. \*
[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md)
warns when given a file path instead of a numbat object; it still
returns `NULL`.

[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md)
no longer creates an empty database file when `sqlite_path` is wrong. It
already errored in that case.

### Deprecations

These are soft-deprecated: they still work, and warn only when called
directly:
[`diffex_groups_old()`](https://whtns.github.io/numbatHelpers/reference/diffex_groups_old.md),
[`heatmap_marker_genes_debug()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes_debug.md),
[`make_numbat_heatmaps_old()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps_old.md),
[`make_rb_scna_ideograms_old()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms_old.md),
[`plot_effect_of_filtering_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_filtering_old.md),
[`plot_effect_of_regression_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_regression_old.md),
[`pull_cluster_orders2()`](https://whtns.github.io/numbatHelpers/reference/pull_cluster_orders2.md),
[`not_sure_what_this_does()`](https://whtns.github.io/numbatHelpers/reference/not_sure_what_this_does.md).

### Tests

- New unit tests for the input checks, numbat I/O, SCNA tables, the
  clone-label database round trip and the path guards.
- New API-stability test against the 0.1.0 exports.

### Package metadata

- Real title, description and author in DESCRIPTION; MIT licence file
  added.
- DESCRIPTION now declares `cli`, `lifecycle`, `rlang` and
  `TxDb.Hsapiens.UCSC.hg38.knownGene`. NAMESPACE already imported TxDb,
  but DESCRIPTION did not list it.
