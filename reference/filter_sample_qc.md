# Basic cell QC filter

Keeps cells with `percent.mt < mito_threshold`,
`nFeature_gene > nFeature_threshold` and
`nCount_gene > nCount_threshold`.

## Usage

``` r
filter_sample_qc(
  seu,
  mito_threshold = 10,
  nCount_threshold = 1000,
  nFeature_threshold = 1000
)
```

## Arguments

- seu:

  A Seurat object.

- mito_threshold:

  Maximum percent mitochondrial reads.

- nCount_threshold:

  Minimum UMI count.

- nFeature_threshold:

  Minimum number of genes detected.

## Value

The filtered Seurat object.

## See also

Other Seurat QC and filtering:
[`drop_bad_cells()`](https://whtns.github.io/numbatHelpers/reference/drop_bad_cells.md),
[`filter_cluster_save_seu()`](https://whtns.github.io/numbatHelpers/reference/filter_cluster_save_seu.md),
[`generate_filtering_cell_counts()`](https://whtns.github.io/numbatHelpers/reference/generate_filtering_cell_counts.md),
[`plot_feature_in_seu()`](https://whtns.github.io/numbatHelpers/reference/plot_feature_in_seu.md),
[`plot_plae_celltype_expression()`](https://whtns.github.io/numbatHelpers/reference/plot_plae_celltype_expression.md),
[`plot_study_cell_stats()`](https://whtns.github.io/numbatHelpers/reference/plot_study_cell_stats.md),
[`read_cells_to_remove()`](https://whtns.github.io/numbatHelpers/reference/read_cells_to_remove.md)
