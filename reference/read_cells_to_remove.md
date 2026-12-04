# Read the manual cell-exclusion workbook

Reads every sheet of an Excel workbook of cells to remove.

## Usage

``` r
read_cells_to_remove(cell_remove_file = "data/cells_to_remove_final.xlsx")
```

## Arguments

- cell_remove_file:

  Path to the `.xlsx` workbook.

## Value

A named list of data frames, one per sheet.

## See also

Other Seurat QC and filtering:
[`drop_bad_cells()`](https://whtns.github.io/numbatHelpers/reference/drop_bad_cells.md),
[`filter_cluster_save_seu()`](https://whtns.github.io/numbatHelpers/reference/filter_cluster_save_seu.md),
[`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md),
[`generate_filtering_cell_counts()`](https://whtns.github.io/numbatHelpers/reference/generate_filtering_cell_counts.md),
[`plot_feature_in_seu()`](https://whtns.github.io/numbatHelpers/reference/plot_feature_in_seu.md),
[`plot_plae_celltype_expression()`](https://whtns.github.io/numbatHelpers/reference/plot_plae_celltype_expression.md),
[`plot_study_cell_stats()`](https://whtns.github.io/numbatHelpers/reference/plot_study_cell_stats.md)
