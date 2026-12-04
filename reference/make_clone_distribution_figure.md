# Figure of clone distribution across clusters

Draws heatmap, phase scatter and clone-distribution panels for one
sample and writes a PDF.

## Usage

``` r
make_clone_distribution_figure(
  seu_path = NULL,
  cluster_order = NULL,
  nb_paths = NULL,
  clone_simplifications = NULL,
  group.bys = "SCT_snn_res.0.6",
  group.by = "SCT_snn_res.0.6",
  assay = "SCT",
  height = 10,
  width = 18,
  equalize_scna_clones = FALSE,
  phase_levels = c("pm", "g1", "g1_s", "s", "s_g2", "g2", "g2_m", "hsp", "hypoxia",
    "other", "s_star"),
  kept_phases = NULL,
  large_clone_comparisons = NULL,
  scna_of_interest = "1q",
  min_cells_per_cluster = 50,
  return_plots = FALSE,
  split_columns = "clusters",
  wo_nb = FALSE,
  plot_path = NULL,
  heatmap_groups = c("G2M.Score", "S.Score", "scna", "clusters"),
  heatmap_arrangement = c("clusters", "scna"),
  file_id = NULL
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

- nb_paths:

  Character vector of numbat `.rds` paths; the one matching this
  sample's accession is used.

- clone_simplifications:

  Named list (per sample) mapping numbat segment ids to SCNA labels, as
  from
  [`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md).

- group.bys:

  Clustering columns to draw.

- group.by:

  Metadata column holding the cluster assignment.

- assay:

  Seurat assay to use.

- height:

  Plot height in inches.

- width:

  Plot width in inches.

- equalize_scna_clones:

  If `TRUE`, downsample so each SCNA clone has the same number of cells.

- phase_levels:

  Character vector of cell-cycle phase labels, in display order.

- kept_phases:

  Phases to keep; `NULL` keeps all of `phase_levels`.

- large_clone_comparisons:

  Named list (per sample) of clone comparisons such as `"2_v_1_1q+"`;
  the clones named in the comparison matching `scna_of_interest` are
  kept.

- scna_of_interest:

  SCNA (e.g. `"1q"`, `"16q"`) whose clone comparison is used.

- min_cells_per_cluster:

  Clusters with fewer cells are dropped.

- return_plots:

  If `TRUE`, return the plot objects instead of the output path.

- split_columns:

  Metadata column used to split heatmap columns.

- wo_nb:

  If `TRUE`, skip the numbat panels.

- plot_path:

  Output file path for the plot.

- heatmap_groups:

  Metadata columns drawn as heatmap annotations.

- heatmap_arrangement:

  Metadata columns used to order heatmap columns.

- file_id:

  Key for the cluster-orders table; defaults to the file name of
  `seu_path`.

## Value

The output PDF path (or the plots if `return_plots = TRUE`).

## See also

Other cell cycle and clusters:
[`assign_phase_cluster_at_resolution()`](https://whtns.github.io/numbatHelpers/reference/assign_phase_cluster_at_resolution.md),
[`calculate_clone_distribution()`](https://whtns.github.io/numbatHelpers/reference/calculate_clone_distribution.md),
[`collect_clusters_from_seus()`](https://whtns.github.io/numbatHelpers/reference/collect_clusters_from_seus.md),
[`compare_cluster_continuous_var()`](https://whtns.github.io/numbatHelpers/reference/compare_cluster_continuous_var.md),
[`compare_markers()`](https://whtns.github.io/numbatHelpers/reference/compare_markers.md),
[`dummy_cluster_order()`](https://whtns.github.io/numbatHelpers/reference/dummy_cluster_order.md),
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
