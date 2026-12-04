# Gene expression across retinal cell types (PLAE)

Plots pseudobulk expression of the genes across PLAE retinal cell types,
read from `data/plae_pseudobulk_counts.csv`.

## Usage

``` r
plot_plae_celltype_expression(mygenes = c("RXRG", "NRL"), plot_type = "box")
```

## Arguments

- mygenes:

  Character vector of gene symbols.

- plot_type:

  `"box"` for box plots.

## Value

A ggplot.

## See also

Other Seurat QC and filtering:
[`drop_bad_cells()`](https://whtns.github.io/numbatHelpers/reference/drop_bad_cells.md),
[`filter_cluster_save_seu()`](https://whtns.github.io/numbatHelpers/reference/filter_cluster_save_seu.md),
[`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md),
[`generate_filtering_cell_counts()`](https://whtns.github.io/numbatHelpers/reference/generate_filtering_cell_counts.md),
[`plot_feature_in_seu()`](https://whtns.github.io/numbatHelpers/reference/plot_feature_in_seu.md),
[`plot_study_cell_stats()`](https://whtns.github.io/numbatHelpers/reference/plot_study_cell_stats.md),
[`read_cells_to_remove()`](https://whtns.github.io/numbatHelpers/reference/read_cells_to_remove.md)
