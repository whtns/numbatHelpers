# Collate per-sample summary PDFs from multiple figure targets

Collate per-sample summary PDFs from multiple figure targets

## Usage

``` r
collate_sample_summary(
  ideogram_res_s06a_unfiltered,
  ideogram_res_s06a_filtered,
  unfiltered_clone_tree_files,
  unfiltered_clone_trees_segments_files,
  filtered_clone_tree_files,
  filtered_clone_trees_segments_files,
  fig_s03a_unfiltered_plots,
  fig_s03a_subset_plots,
  unfiltered_numbat_expression,
  filtered_numbat_expression,
  unfiltered_numbat_bulk_clones,
  filtered_numbat_bulk_clones,
  filtering_cell_counts_table = NULL,
  cell_depth_sqlite = "batch_hashes.sqlite",
  density = 300
)
```

## Arguments

- ideogram_res_s06a_unfiltered:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- ideogram_res_s06a_filtered:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- unfiltered_clone_tree_files:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- unfiltered_clone_trees_segments_files:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- filtered_clone_tree_files:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- filtered_clone_trees_segments_files:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- fig_s03a_unfiltered_plots:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- fig_s03a_subset_plots:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- unfiltered_numbat_expression:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- filtered_numbat_expression:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- unfiltered_numbat_bulk_clones:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- filtered_numbat_bulk_clones:

  Character vector (or list) of the per-sample PDF paths for this panel;
  files are matched to the sample by accession.

- filtering_cell_counts_table:

  Optional path to the filtering cell-count CSV (see
  [`generate_filtering_cell_counts()`](https://whtns.github.io/numbatHelpers/reference/generate_filtering_cell_counts.md)).

- cell_depth_sqlite:

  SQLite database holding per-cell read depth.

- density:

  Render density in DPI (default 300)

## Value

Path to the combined per-sample PDF
