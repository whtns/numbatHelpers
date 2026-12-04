# Cell-cycle distribution of clones

Plots how the clones of the `scna_of_interest` comparison distribute
over the levels of `var_y` (by default phase).

## Usage

``` r
plot_clone_cc_plots(
  seu_path,
  large_clone_comparisons = NULL,
  scna_of_interest = "1q",
  var_y = "phase_level",
  summary_function = c("total", "partial"),
  kept_phases = c("pm", "g1", "g1_s", "s", "s_g2", "g2", "g2_m"),
  labeled_values = c("g2_m"),
  var_y_levels = NULL
)
```

## Arguments

- seu_path:

  Path to a Seurat object saved as `.rds` (typically
  `*_filtered_seu.rds`).

- large_clone_comparisons:

  Named list (per sample) of clone comparisons such as `"2_v_1_1q+"`;
  the clones named in the comparison matching `scna_of_interest` are
  kept.

- scna_of_interest:

  SCNA (e.g. `"1q"`, `"16q"`) whose clone comparison is used.

- var_y:

  Metadata column plotted on the y axis.

- summary_function:

  `"total"` or `"partial"` summary.

- kept_phases:

  Phases to keep; `NULL` keeps all of `phase_levels`.

- labeled_values:

  Levels of `var_y` to label.

- var_y_levels:

  Order of `var_y` levels; defaults to the factor levels.

## Value

A list of ggplots.

## See also

Other cell cycle and clusters:
[`assign_phase_cluster_at_resolution()`](https://whtns.github.io/numbatHelpers/reference/assign_phase_cluster_at_resolution.md),
[`calculate_clone_distribution()`](https://whtns.github.io/numbatHelpers/reference/calculate_clone_distribution.md),
[`collect_clusters_from_seus()`](https://whtns.github.io/numbatHelpers/reference/collect_clusters_from_seus.md),
[`compare_cluster_continuous_var()`](https://whtns.github.io/numbatHelpers/reference/compare_cluster_continuous_var.md),
[`compare_markers()`](https://whtns.github.io/numbatHelpers/reference/compare_markers.md),
[`dummy_cluster_order()`](https://whtns.github.io/numbatHelpers/reference/dummy_cluster_order.md),
[`make_clone_distribution_figure()`](https://whtns.github.io/numbatHelpers/reference/make_clone_distribution_figure.md),
[`make_clustree_for_clone_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_clustree_for_clone_comparison.md),
[`make_clustrees_for_sample()`](https://whtns.github.io/numbatHelpers/reference/make_clustrees_for_sample.md),
[`plot_cc()`](https://whtns.github.io/numbatHelpers/reference/plot_cc.md),
[`plot_clone_pearls()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_pearls.md),
[`plot_markers_by_cell_cycle()`](https://whtns.github.io/numbatHelpers/reference/plot_markers_by_cell_cycle.md),
[`plot_phase_distribution_of_all_samples_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_phase_distribution_of_all_samples_by_scna.md),
[`plot_seu_clusters_and_markers()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_clusters_and_markers.md),
[`read_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_dictionary.md),
[`score_pca()`](https://whtns.github.io/numbatHelpers/reference/score_pca.md)
