# Marker heatmap for an integrated object

Integrated-object version of
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md).

## Usage

``` r
plot_seu_marker_heatmap_integrated(
  seu_path = NULL,
  cluster_order = NULL,
  clone_simplifications = NULL,
  group.by = "SCT_snn_res.0.6",
  assay = "SCT",
  label = "_filtered_",
  height = 10,
  width = 18,
  equalize_scna_clones = FALSE,
  phase_levels = c("pm", "g1", "g1_s", "s", "s_g2", "g2", "g2_m", "hsp", "hypoxia",
    "other", "s_star"),
  kept_phases = NULL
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

- clone_simplifications:

  Named list (per sample) mapping numbat segment ids to SCNA labels, as
  from
  [`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md).

- group.by:

  Metadata column holding the cluster assignment.

- assay:

  Seurat assay to use.

- label:

  Text inserted into the output file name.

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

## Value

The output PDF path.

## See also

Other integration:
[`assemble_diploid_seu()`](https://whtns.github.io/numbatHelpers/reference/assemble_diploid_seu.md),
[`integration_by_scna_clones()`](https://whtns.github.io/numbatHelpers/reference/integration_by_scna_clones.md),
[`make_integrated_collage()`](https://whtns.github.io/numbatHelpers/reference/make_integrated_collage.md),
[`seu_integrate_rbs()`](https://whtns.github.io/numbatHelpers/reference/seu_integrate_rbs.md),
[`subset_seu_by_clones()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_clones.md)
