# Cell-cycle scatter coloured by cluster

Plots S vs G2M scores per cell, coloured by `color.by`, optionally
faceted by cluster.

## Usage

``` r
plot_cc(
  object = NULL,
  group.by = "gene_snn_res.0.6",
  assay = "gene",
  label = "_filtered_",
  color.by = "batch",
  mytitle = "Title",
  faceted = TRUE,
  pt.size = 1,
  phase_levels = c("g1", "g1_s", "s", "s_g2", "g2", "g2_m", "pm", "hsp", "hypoxia",
    "other", "s_star"),
  kept_phases = NULL
)
```

## Arguments

- object:

  A Seurat object.

- group.by:

  Metadata column holding the cluster assignment.

- assay:

  Seurat assay to use.

- label:

  Text inserted into the output file name.

- color.by:

  Metadata column for point colour.

- mytitle:

  Plot title.

- faceted:

  Facet by cluster.

- pt.size:

  Point size.

- phase_levels:

  Character vector of cell-cycle phase labels, in display order.

- kept_phases:

  Phases to keep; `NULL` keeps all of `phase_levels`.

## Value

A ggplot or patchwork.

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
[`plot_clone_cc_plots()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_cc_plots.md),
[`plot_clone_pearls()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_pearls.md),
[`plot_markers_by_cell_cycle()`](https://whtns.github.io/numbatHelpers/reference/plot_markers_by_cell_cycle.md),
[`plot_phase_distribution_of_all_samples_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_phase_distribution_of_all_samples_by_scna.md),
[`plot_seu_clusters_and_markers()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_clusters_and_markers.md),
[`read_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_dictionary.md),
[`score_pca()`](https://whtns.github.io/numbatHelpers/reference/score_pca.md)
