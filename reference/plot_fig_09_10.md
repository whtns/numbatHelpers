# Figures 9 and 10

Recurrent-gene dot plots and enrichment comparison across corresponding
clusters.

## Usage

``` r
plot_fig_09_10(
  seu_subset,
  corresponding_seus,
  corresponding_clusters_diffex,
  corresponding_clusters_enrichments,
  plot_path = "result/dotplot_recurre.pdf",
  widths = rep(8, 3),
  heights = rep(12, 3),
  common_seus = NULL,
  ...
)
```

## Arguments

- seu_subset:

  Seurat paths to include.

- corresponding_seus:

  All Seurat paths with corresponding clusters.

- corresponding_clusters_diffex:

  Differential expression per corresponding cluster.

- corresponding_clusters_enrichments:

  Enrichment per corresponding cluster.

- plot_path:

  Output file path for the plot.

- widths:

  Page widths.

- heights:

  Page heights.

- common_seus:

  Objects used for the enrichment comparison; defaults to `seu_subset`.

- ...:

  Passed to
  [`dotplot_recurrent_genes()`](https://whtns.github.io/numbatHelpers/reference/dotplot_recurrent_genes.md).

## Value

The output PDF path.

## See also

Other paper figures and tables:
[`compile_subtype_violins()`](https://whtns.github.io/numbatHelpers/reference/compile_subtype_violins.md),
[`make_table_s09()`](https://whtns.github.io/numbatHelpers/reference/make_table_s09.md),
[`make_table_s10()`](https://whtns.github.io/numbatHelpers/reference/make_table_s10.md),
[`montage_images()`](https://whtns.github.io/numbatHelpers/reference/montage_images.md),
[`plot_fig_01()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_01.md),
[`plot_fig_02()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_02.md),
[`plot_fig_04_05_panels()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_04_05_panels.md)
