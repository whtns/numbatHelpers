# Marker heatmap from explicit gene lists (deprecated)

**Deprecated.**

Deprecated in 0.1.1 in favour of
[`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md);
it still works but warns when called directly.

Draws the genes in `gene_lists` that are variable features as a
ComplexHeatmap. Deprecated: use
[`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md)
or
[`seu_complex_heatmap()`](https://whtns.github.io/numbatHelpers/reference/seu_complex_heatmap.md).

## Usage

``` r
heatmap_marker_genes_debug(
  seu,
  gene_lists,
  label = "",
  marker_col = "clusters",
  group.by = c("clusters", "scna", "hypoxia1", "hypoxia2"),
  col_arrangement = c("clusters", "hypoxia1"),
  split_columns = "clusters",
  ...
)
```

## Arguments

- seu:

  A Seurat object.

- gene_lists:

  Named list of gene-symbol vectors (one module score per element).

- label:

  Text inserted into the output file name.

- marker_col:

  Name of the clustering whose markers are read from `seu@misc$markers`.

- group.by:

  Metadata column holding the cluster assignment.

- col_arrangement:

  Metadata columns used to order heatmap columns.

- split_columns:

  Metadata column used to split heatmap columns.

- ...:

  Passed on to the underlying function.

## Value

A ggplot (via ggplotify) of the heatmap.

## See also

Other deprecated:
[`diffex_groups_old()`](https://whtns.github.io/numbatHelpers/reference/diffex_groups_old.md),
[`make_numbat_heatmaps_old()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps_old.md),
[`make_rb_scna_ideograms_old()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms_old.md),
[`not_sure_what_this_does()`](https://whtns.github.io/numbatHelpers/reference/not_sure_what_this_does.md),
[`plot_effect_of_filtering_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_filtering_old.md),
[`plot_effect_of_regression_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_regression_old.md),
[`pull_cluster_orders2()`](https://whtns.github.io/numbatHelpers/reference/pull_cluster_orders2.md)
