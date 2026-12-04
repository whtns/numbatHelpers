# Marker-heatmap collage for the clones of one SCNA

Like
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md)
but restricted to the two clones of the `scna_of_interest` comparison.

## Usage

``` r
plot_seu_marker_heatmap_by_scna(
  seu_path = NULL,
  cluster_order = NULL,
  nb_paths = NULL,
  clone_simplifications = NULL,
  group.by = "SCT_snn_res.0.6",
  assay = "SCT",
  height = 10,
  width = 18,
  equalize_scna_clones = FALSE,
  phase_levels = c("pm", "g1", "g1_s", "s", "s_g2", "g2", "g2_m", "hsp", "hypoxia",
    "other", "s_star"),
  kept_phases = NULL,
  rb_scna_samples,
  large_clone_comparisons,
  scna_of_interest = "1q",
  min_cells_per_cluster = 50,
  return_plots = FALSE,
  split_columns = "clusters",
  tmp_plot_path = FALSE,
  hypoxia_expr = NULL,
  run_hypoxia_clustering = FALSE,
  cluster_resolutions = seq(0.2, 1, by = 0.2)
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

- rb_scna_samples:

  Samples carrying the SCNA of interest.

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

- tmp_plot_path:

  If `TRUE`, write to a temporary file instead of `results/`.

- hypoxia_expr:

  Optional R expression (string) evaluated in `seu@meta.data` to subset
  cells, e.g. `"hypoxia_score < 0.5"`.

- run_hypoxia_clustering:

  If `TRUE` (and `hypoxia_expr` is set), re-cluster after subsetting.

- cluster_resolutions:

  Clustering resolutions used when re-clustering.

## Value

The output PDF path (or the plots if `return_plots = TRUE`).

## See also

Other heatmaps and clone trees:
[`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md),
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md),
[`make_rb_scna_ideograms()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms.md),
[`numeric_col_fun()`](https://whtns.github.io/numbatHelpers/reference/numeric_col_fun.md),
[`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md),
[`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md),
[`plot_numbat_w_phylo()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_w_phylo.md),
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md),
[`plot_seu_marker_heatmap_by_scna_ara()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna_ara.md),
[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md),
[`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md)
