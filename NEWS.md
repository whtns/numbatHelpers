# numbatHelpers (development version)

* New article `vignette("plotting")` draws the SCNA map, the segment table, the per-cell
  posteriors and the clone sizes from the bundled example, and lists the plots that need
  real data.
* `plot_numbat_scna_map()`, `plot_numbat_scna_table()` and `plot_variability_at_SCNA()`
  have runnable examples, so their reference pages show the figure.
* The README shows an example SCNA map.

# numbatHelpers 0.1.1

Documentation and usability. No export was removed, renamed or given different
arguments or defaults (checked by `tests/testthat/test-api-stability.R`).

## Documentation

* Every exported function has a help page. 70 were missing one, and about 80 had
  auto-generated placeholder titles ("Perform x operation"); these are rewritten.
  Stale `@param` entries now match the arguments. Roxygen blocks written for inner
  helper functions were merging into their parent's help page; they are now plain
  comments.
* Functions are grouped into families (`@family`), linked from each help page and
  used for the pkgdown reference index.
* New README, package help page (`?numbatHelpers`), and vignette
  `vignette("getting-started")`.
* New `numbatHelpers_example()`: a small bundled numbat result (60 cells, 3 clones)
  for examples, the vignette and tests.
* Runnable examples for the core functions, and `\dontrun` examples showing the
  call shape for the Seurat-dependent ones.
* pkgdown configuration (`_pkgdown.yml`); the site builds locally into `docs/`.

## Clearer errors

These functions now check their inputs and say what is wrong. They stop only where they
already failed before, but with a clearer message:
`retrieve_numbat_rds_files()`, `make_numbat_heatmaps()`, `plot_clone_tree()`,
`save_clone_tree_from_path()`, `compute_clone_simplifications()`,
`find_diffex_clones()`, `find_diffex_bw_clones_for_each_cluster()`,
`read_clone_labels()`, `paper_integrated_path()`.

New warnings where a result used to be silently empty:
* `retrieve_numbat_rds_files()` warns when it finds no numbat results.
* `numbat_scna_table()` warns when given a file path instead of a numbat object; it
  still returns `NULL`.

`read_clone_labels()` no longer creates an empty database file when `sqlite_path` is
wrong. It already errored in that case.

## Deprecations

These are soft-deprecated: they still work, and warn only when called directly:
`diffex_groups_old()`, `heatmap_marker_genes_debug()`, `make_numbat_heatmaps_old()`,
`make_rb_scna_ideograms_old()`, `plot_effect_of_filtering_old()`,
`plot_effect_of_regression_old()`, `pull_cluster_orders2()`,
`not_sure_what_this_does()`.

## Tests

* New unit tests for the input checks, numbat I/O, SCNA tables, the clone-label
  database round trip and the path guards.
* New API-stability test against the 0.1.0 exports.

## Package metadata

* Real title, description and author in DESCRIPTION; MIT licence file added.
* DESCRIPTION now declares `cli`, `lifecycle`, `rlang` and
  `TxDb.Hsapiens.UCSC.hg38.knownGene`. NAMESPACE already imported TxDb, but
  DESCRIPTION did not list it.
