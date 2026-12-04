# Table of cell counts at each filtering step

Combines the filter-inspection metadata with the filtered and
low-hypoxia objects into one cell-count table per sample, written to
`out_csv`.

## Usage

``` r
generate_filtering_cell_counts(
  filtered_seus,
  seus_low_hypoxia,
  filter_inspection_metadata,
  sqlite_path = "batch_hashes.sqlite",
  out_csv = "results/filtering_cell_counts.csv"
)
```

## Arguments

- filtered_seus:

  Filtered Seurat `.rds` paths.

- seus_low_hypoxia:

  Low-hypoxia Seurat `.rds` paths.

- filter_inspection_metadata:

  List of per-sample metadata frames from
  [`extract_filter_metadata()`](https://whtns.github.io/numbatHelpers/reference/extract_filter_metadata.md).

- sqlite_path:

  Path to the project SQLite database (`batch_hashes.sqlite`).

- out_csv:

  Output CSV path.

## Value

The path of the CSV.

## See also

Other Seurat QC and filtering:
[`drop_bad_cells()`](https://whtns.github.io/numbatHelpers/reference/drop_bad_cells.md),
[`filter_cluster_save_seu()`](https://whtns.github.io/numbatHelpers/reference/filter_cluster_save_seu.md),
[`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md),
[`plot_feature_in_seu()`](https://whtns.github.io/numbatHelpers/reference/plot_feature_in_seu.md),
[`plot_plae_celltype_expression()`](https://whtns.github.io/numbatHelpers/reference/plot_plae_celltype_expression.md),
[`plot_study_cell_stats()`](https://whtns.github.io/numbatHelpers/reference/plot_study_cell_stats.md),
[`read_cells_to_remove()`](https://whtns.github.io/numbatHelpers/reference/read_cells_to_remove.md)
