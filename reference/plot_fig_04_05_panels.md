# Panels for figures 4 and 5

Draws the heatmap and phase-scatter panels used in Figures 4 and 5.

## Usage

``` r
plot_fig_04_05_panels(
  seu_path = NULL,
  cluster_order = NULL,
  nb_paths = NULL,
  clone_simplifications = NULL,
  group.by = "SCT_snn_res.0.6",
  assay = "SCT",
  height = 10,
  width = 14,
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
  heatmap_groups = c("G2M.Score", "S.Score", "scna", "clusters", "batch"),
  heatmap_arrangement = c("clusters", "scna", "batch")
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

- heatmap_groups:

  Metadata columns drawn as heatmap annotations.

- heatmap_arrangement:

  Metadata columns used to order heatmap columns.

## Value

The output PDF path.

## See also

Other paper figures and tables:
[`compile_subtype_violins()`](https://whtns.github.io/numbatHelpers/reference/compile_subtype_violins.md),
[`make_table_s09()`](https://whtns.github.io/numbatHelpers/reference/make_table_s09.md),
[`make_table_s10()`](https://whtns.github.io/numbatHelpers/reference/make_table_s10.md),
[`montage_images()`](https://whtns.github.io/numbatHelpers/reference/montage_images.md),
[`plot_fig_01()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_01.md),
[`plot_fig_02()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_02.md),
[`plot_fig_09_10()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_09_10.md)
