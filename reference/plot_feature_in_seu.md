# FeaturePlot of a sample with numbat clones

Reads `output/seurat/<id>_seu.rds`, applies
[`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md),
adds the numbat clones and calls
[`Seurat::FeaturePlot()`](https://satijalab.org/seurat/reference/FeaturePlot.html).

## Usage

``` r
plot_feature_in_seu(numbat_rds_file, ...)
```

## Arguments

- numbat_rds_file:

  Path to one numbat result saved as `.rds` (`*_numbat.rds`).

- ...:

  Passed to
  [`Seurat::FeaturePlot()`](https://satijalab.org/seurat/reference/FeaturePlot.html)
  (e.g. `features`).

## Value

A ggplot.

## See also

Other Seurat QC and filtering:
[`drop_bad_cells()`](https://whtns.github.io/numbatHelpers/reference/drop_bad_cells.md),
[`filter_cluster_save_seu()`](https://whtns.github.io/numbatHelpers/reference/filter_cluster_save_seu.md),
[`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md),
[`generate_filtering_cell_counts()`](https://whtns.github.io/numbatHelpers/reference/generate_filtering_cell_counts.md),
[`plot_plae_celltype_expression()`](https://whtns.github.io/numbatHelpers/reference/plot_plae_celltype_expression.md),
[`plot_study_cell_stats()`](https://whtns.github.io/numbatHelpers/reference/plot_study_cell_stats.md),
[`read_cells_to_remove()`](https://whtns.github.io/numbatHelpers/reference/read_cells_to_remove.md)
