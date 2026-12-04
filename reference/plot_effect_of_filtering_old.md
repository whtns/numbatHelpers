# Create a plot visualization

**Deprecated.**

Deprecated in 0.1.1 in favour of
[`plot_effect_of_filtering()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_filtering.md);
it still works but warns when called directly.

## Usage

``` r
plot_effect_of_filtering_old(
  unfiltered_seu_path,
  filtered_seu_path,
  group.by = "SCT_snn_res.0.6"
)
```

## Arguments

- unfiltered_seu_path:

  Path to the unfiltered Seurat `.rds`.

- filtered_seu_path:

  Path to the filtered Seurat `.rds`.

- group.by:

  Metadata column holding the cluster assignment.

## Value

ggplot2 plot object

## See also

Other deprecated:
[`diffex_groups_old()`](https://whtns.github.io/numbatHelpers/reference/diffex_groups_old.md),
[`heatmap_marker_genes_debug()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes_debug.md),
[`make_numbat_heatmaps_old()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps_old.md),
[`make_rb_scna_ideograms_old()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms_old.md),
[`not_sure_what_this_does()`](https://whtns.github.io/numbatHelpers/reference/not_sure_what_this_does.md),
[`plot_effect_of_regression_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_regression_old.md),
[`pull_cluster_orders2()`](https://whtns.github.io/numbatHelpers/reference/pull_cluster_orders2.md)
