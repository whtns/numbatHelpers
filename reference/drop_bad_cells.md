# Remove unwanted cell types from a Seurat object

Drops cells whose `type` is in `bad_cell_types` and saves the result
next to the input as `*_dropped_cells_seu.rds`.

## Usage

``` r
drop_bad_cells(
  seu_path,
  bad_cell_types = c("RPCs", "Late RPCs", c("Red Blood Cells", "Microglia",
    "Muller Glia", "RPE", "Horizontal Cells", "Rod Bipolar Cells", "Pericytes",
    "Bipolar Cells", "Astrocytes", "Endothelial", "Schwann", "Fibroblasts"))
)
```

## Arguments

- seu_path:

  Path to a Seurat object saved as `.rds` (typically
  `*_filtered_seu.rds`).

- bad_cell_types:

  Cell types (values of `seu$type`) to remove.

## Value

The input `seu_path` (unchanged, for targets chaining).

## See also

Other Seurat QC and filtering:
[`filter_cluster_save_seu()`](https://whtns.github.io/numbatHelpers/reference/filter_cluster_save_seu.md),
[`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md),
[`generate_filtering_cell_counts()`](https://whtns.github.io/numbatHelpers/reference/generate_filtering_cell_counts.md),
[`plot_feature_in_seu()`](https://whtns.github.io/numbatHelpers/reference/plot_feature_in_seu.md),
[`plot_plae_celltype_expression()`](https://whtns.github.io/numbatHelpers/reference/plot_plae_celltype_expression.md),
[`plot_study_cell_stats()`](https://whtns.github.io/numbatHelpers/reference/plot_study_cell_stats.md),
[`read_cells_to_remove()`](https://whtns.github.io/numbatHelpers/reference/read_cells_to_remove.md)
