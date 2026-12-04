# Collage of heatmap, phase and clone panels for an integrated object

Integrated-object version of the per-sample marker-heatmap collage.

## Usage

``` r
make_integrated_collage(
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
  large_clone_comparisons = NULL,
  scna_of_interest = "1q",
  min_cells_per_cluster = 50,
  return_plots = FALSE,
  split_columns = "clusters",
  wo_nb = FALSE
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

## Value

The output PDF path (or the plots if `return_plots = TRUE`).

## See also

Other integration:
[`assemble_diploid_seu()`](https://whtns.github.io/numbatHelpers/reference/assemble_diploid_seu.md),
[`integration_by_scna_clones()`](https://whtns.github.io/numbatHelpers/reference/integration_by_scna_clones.md),
[`plot_seu_marker_heatmap_integrated()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_integrated.md),
[`seu_integrate_rbs()`](https://whtns.github.io/numbatHelpers/reference/seu_integrate_rbs.md),
[`subset_seu_by_clones()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_clones.md)
