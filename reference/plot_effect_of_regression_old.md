# Effect of regression on clustering, old layout (deprecated)

**Deprecated.**

Deprecated in 0.1.1 in favour of
[`plot_effect_of_regression()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_regression.md);
it still works but warns when called directly.

## Usage

``` r
plot_effect_of_regression_old(
  filtered_seu_path,
  regressed_seu_path,
  resolution = "0.4",
  group.by = "SCT_snn_res.0.6"
)
```

## Arguments

- filtered_seu_path:

  File path

- regressed_seu_path:

  File path

- resolution:

  Character string (default: "0.4")

- group.by:

  Character string (default: "SCT_snn_res.0.6")

## Value

ggplot2 plot object

## See also

Other deprecated:
[`diffex_groups_old()`](https://whtns.github.io/numbatHelpers/reference/diffex_groups_old.md),
[`heatmap_marker_genes_debug()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes_debug.md),
[`make_numbat_heatmaps_old()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps_old.md),
[`make_rb_scna_ideograms_old()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms_old.md),
[`not_sure_what_this_does()`](https://whtns.github.io/numbatHelpers/reference/not_sure_what_this_does.md),
[`plot_effect_of_filtering_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_filtering_old.md),
[`pull_cluster_orders2()`](https://whtns.github.io/numbatHelpers/reference/pull_cluster_orders2.md)
