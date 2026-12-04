# Clustree coloured by clone proportions for a clone pair

Draws a clustree of the resolution sweep, restricted to the clones in
`clone_set`, with nodes coloured by clone proportion.

## Usage

``` r
make_clustree_for_clone_comparison(
  seu,
  sample_id,
  clone_set,
  mylabel = "sample_id",
  assay = "SCT",
  resolutions = seq(0.2, 1, by = 0.2),
  fisher_p_val_threshold = 0.1
)
```

## Arguments

- seu:

  A Seurat object.

- sample_id:

  Sample identifier (e.g. `"SRX10264523"`).

- clone_set:

  SCNA labels (values of `seu$scna`) to keep.

- mylabel:

  Label used in titles and file names.

- assay:

  Seurat assay to use.

- resolutions:

  Clustering resolutions to compare.

- fisher_p_val_threshold:

  Fisher test p-value threshold for marking clusters enriched in a
  clone.

## Value

A clustree plot.

## See also

Other cell cycle and clusters:
[`assign_phase_cluster_at_resolution()`](https://whtns.github.io/numbatHelpers/reference/assign_phase_cluster_at_resolution.md),
[`calculate_clone_distribution()`](https://whtns.github.io/numbatHelpers/reference/calculate_clone_distribution.md),
[`collect_clusters_from_seus()`](https://whtns.github.io/numbatHelpers/reference/collect_clusters_from_seus.md),
[`compare_cluster_continuous_var()`](https://whtns.github.io/numbatHelpers/reference/compare_cluster_continuous_var.md),
[`compare_markers()`](https://whtns.github.io/numbatHelpers/reference/compare_markers.md),
[`dummy_cluster_order()`](https://whtns.github.io/numbatHelpers/reference/dummy_cluster_order.md),
[`make_clone_distribution_figure()`](https://whtns.github.io/numbatHelpers/reference/make_clone_distribution_figure.md),
[`make_clustrees_for_sample()`](https://whtns.github.io/numbatHelpers/reference/make_clustrees_for_sample.md),
[`plot_cc()`](https://whtns.github.io/numbatHelpers/reference/plot_cc.md),
[`plot_clone_cc_plots()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_cc_plots.md),
[`plot_clone_pearls()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_pearls.md),
[`plot_markers_by_cell_cycle()`](https://whtns.github.io/numbatHelpers/reference/plot_markers_by_cell_cycle.md),
[`plot_phase_distribution_of_all_samples_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_phase_distribution_of_all_samples_by_scna.md),
[`plot_seu_clusters_and_markers()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_clusters_and_markers.md),
[`read_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_dictionary.md),
[`score_pca()`](https://whtns.github.io/numbatHelpers/reference/score_pca.md)
