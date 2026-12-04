# Per-study cell QC distributions

Ridge plots of UMIs, genes and mitochondrial percentage per sample,
coloured by study, with the QC thresholds marked.

## Usage

``` r
plot_study_cell_stats(
  study_cell_stats,
  plot_path = tempfile(fileext = ".pdf"),
  umi_threshold = 1000,
  genes_threshold = 1000,
  mito_threshold = 5,
  mito_expansion = 0.8,
  bandwidth = 0.35,
  plot_height = NULL,
  ...
)
```

## Arguments

- study_cell_stats:

  Per-cell table with `study`, `sample_id`, `nCount_gene`,
  `nFeature_gene` and `percent.mt`.

- plot_path:

  Output file path for the plot.

- umi_threshold:

  UMI threshold line.

- genes_threshold:

  Gene threshold line.

- mito_threshold:

  Mitochondrial threshold line.

- mito_expansion:

  Axis expansion for the mito panel.

- bandwidth:

  Ridge bandwidth.

- plot_height:

  Plot height; computed from the number of samples if `NULL`.

- ...:

  Unused.

## Value

The output PDF path.

## See also

Other Seurat QC and filtering:
[`drop_bad_cells()`](https://whtns.github.io/numbatHelpers/reference/drop_bad_cells.md),
[`filter_cluster_save_seu()`](https://whtns.github.io/numbatHelpers/reference/filter_cluster_save_seu.md),
[`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md),
[`generate_filtering_cell_counts()`](https://whtns.github.io/numbatHelpers/reference/generate_filtering_cell_counts.md),
[`plot_feature_in_seu()`](https://whtns.github.io/numbatHelpers/reference/plot_feature_in_seu.md),
[`plot_plae_celltype_expression()`](https://whtns.github.io/numbatHelpers/reference/plot_plae_celltype_expression.md),
[`read_cells_to_remove()`](https://whtns.github.io/numbatHelpers/reference/read_cells_to_remove.md)
