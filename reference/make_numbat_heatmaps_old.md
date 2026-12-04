# Old numbat heatmap from one numbat result (deprecated)

**Deprecated.**

Deprecated in 0.1.1 in favour of
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md);
it still works but warns when called directly.

## Usage

``` r
make_numbat_heatmaps_old(
  numbat_rds_file,
  filter_expressions = NULL,
  cluster_dictionary,
  p_min = 0.9,
  line_width = 0.1,
  extension = ""
)
```

## Arguments

- numbat_rds_file:

  Path to a numbat `.rds`.

- filter_expressions:

  Optional filter expressions applied to the metadata.

- cluster_dictionary:

  Per-sample cluster dictionary.

- p_min:

  Minimum CNV posterior shown.

- line_width:

  Heatmap line width.

- extension:

  Suffix added to output file names.

## Value

Output plot paths.

## See also

Other deprecated:
[`diffex_groups_old()`](https://whtns.github.io/numbatHelpers/reference/diffex_groups_old.md),
[`heatmap_marker_genes_debug()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes_debug.md),
[`make_rb_scna_ideograms_old()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms_old.md),
[`not_sure_what_this_does()`](https://whtns.github.io/numbatHelpers/reference/not_sure_what_this_does.md),
[`plot_effect_of_filtering_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_filtering_old.md),
[`plot_effect_of_regression_old()`](https://whtns.github.io/numbatHelpers/reference/plot_effect_of_regression_old.md),
[`pull_cluster_orders2()`](https://whtns.github.io/numbatHelpers/reference/pull_cluster_orders2.md)
