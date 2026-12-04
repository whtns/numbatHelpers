# Collect cluster sizes from several Seurat objects

Reads each object and counts cells per cluster at resolutions 0.2 to
1.0.

## Usage

``` r
collect_clusters_from_seus(filtered_seus)
```

## Arguments

- filtered_seus:

  Character vector of filtered Seurat `.rds` paths.

## Value

A nested list: sample, then resolution, then a tibble of cluster sizes.

## See also

Other cell cycle and clusters:
[`assign_phase_cluster_at_resolution()`](https://whtns.github.io/numbatHelpers/reference/assign_phase_cluster_at_resolution.md),
[`calculate_clone_distribution()`](https://whtns.github.io/numbatHelpers/reference/calculate_clone_distribution.md),
[`compare_cluster_continuous_var()`](https://whtns.github.io/numbatHelpers/reference/compare_cluster_continuous_var.md),
[`compare_markers()`](https://whtns.github.io/numbatHelpers/reference/compare_markers.md),
[`dummy_cluster_order()`](https://whtns.github.io/numbatHelpers/reference/dummy_cluster_order.md),
[`make_clone_distribution_figure()`](https://whtns.github.io/numbatHelpers/reference/make_clone_distribution_figure.md),
[`make_clustree_for_clone_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_clustree_for_clone_comparison.md),
[`make_clustrees_for_sample()`](https://whtns.github.io/numbatHelpers/reference/make_clustrees_for_sample.md),
[`plot_cc()`](https://whtns.github.io/numbatHelpers/reference/plot_cc.md),
[`plot_clone_cc_plots()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_cc_plots.md),
[`plot_clone_pearls()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_pearls.md),
[`plot_markers_by_cell_cycle()`](https://whtns.github.io/numbatHelpers/reference/plot_markers_by_cell_cycle.md),
[`plot_phase_distribution_of_all_samples_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_phase_distribution_of_all_samples_by_scna.md),
[`plot_seu_clusters_and_markers()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_clusters_and_markers.md),
[`read_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_dictionary.md),
[`score_pca()`](https://whtns.github.io/numbatHelpers/reference/score_pca.md)
