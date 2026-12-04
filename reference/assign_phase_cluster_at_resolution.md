# Label clusters with cell-cycle phases at one resolution

Reads a Seurat object and joins the per-cluster phase labels from
`cluster_order` at the requested resolution.

## Usage

``` r
assign_phase_cluster_at_resolution(
  seu_path = NULL,
  cluster_order = NULL,
  assay = "SCT",
  resolution = 1,
  phase_levels = c("pm", "g1", "g1_s", "s", "s_g2", "g2", "g2_m", "hsp", "hypoxia",
    "other", "s_star")
)
```

## Arguments

- seu_path:

  Path to a Seurat object saved as `.rds` (typically
  `*_filtered_seu.rds`).

- cluster_order:

  Named list of cluster-order tables keyed by file name (as from
  [`read_cluster_orders_table()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_orders_table.md)),
  or `NULL` to use the clusters as found.

- assay:

  Seurat assay to use.

- resolution:

  Index into the per-file cluster-order list (which resolution to use).

- phase_levels:

  Character vector of cell-cycle phase labels, in display order.

## Value

The Seurat object with phase labels added.

## See also

Other cell cycle and clusters:
[`calculate_clone_distribution()`](https://whtns.github.io/numbatHelpers/reference/calculate_clone_distribution.md),
[`collect_clusters_from_seus()`](https://whtns.github.io/numbatHelpers/reference/collect_clusters_from_seus.md),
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
