# Per-sample marker-heatmap collage

The main per-sample collage: marker heatmap with clone, phase and score
annotations, clone UMAPs, stacked bars, optional clustree, segment tree
and read-depth panels.

## Usage

``` r
plot_seu_marker_heatmap(
  seu_path = NULL,
  cluster_order = NULL,
  nb_paths = NULL,
  clone_simplifications = NULL,
  group.by = "SCT_snn_res.0.6",
  assay = "SCT",
  label = "_filtered_",
  height = 10,
  width = 18,
  equalize_scna_clones = FALSE,
  display_cells = NULL,
  bar_var = "clone",
  phase_levels = c("pm", "g1", "g1_s", "s", "s_g2", "g2", "g2_m", "hsp", "hypoxia",
    "other", "s_star"),
  kept_phases = NULL,
  tmp_plot_path = FALSE,
  hypoxia_expr = NULL,
  run_hypoxia_clustering = FALSE,
  cluster_resolutions = seq(0.2, 1, by = 0.2),
  bar_signif = FALSE,
  bar_signif_min_cells = 20,
  column_label_rot = 45,
  segment_tree = TRUE,
  clustree = TRUE,
  mark_removed_col = NULL,
  score_annotations = NULL,
  read_depth = FALSE,
  score_annotation_hues = c(G2M.Score = "#F8766D", S.Score = "#00BFC4", hypoxia_score =
    "#762A83", mito_score = "#8C510A")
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

- label:

  Text inserted into the output file name.

- height:

  Plot height in inches.

- width:

  Plot width in inches.

- equalize_scna_clones:

  If `TRUE`, downsample so each SCNA clone has the same number of cells.

- display_cells:

  Optional cells to show.

- bar_var:

  Variable for the stacked bars (`"clone"`).

- phase_levels:

  Character vector of cell-cycle phase labels, in display order.

- kept_phases:

  Phases to keep; `NULL` keeps all of `phase_levels`.

- tmp_plot_path:

  If `TRUE`, write to a temporary file instead of `results/`.

- hypoxia_expr:

  Optional R expression (string) evaluated in `seu@meta.data` to subset
  cells, e.g. `"hypoxia_score < 0.5"`.

- run_hypoxia_clustering:

  If `TRUE` (and `hypoxia_expr` is set), re-cluster after subsetting.

- cluster_resolutions:

  Clustering resolutions used when re-clustering.

- bar_signif:

  Mark significant bars.

- bar_signif_min_cells:

  Minimum cells for the significance test.

- column_label_rot:

  Rotation of column labels.

- segment_tree:

  Add the segment clone tree.

- clustree:

  Add a clustree panel of the resolution sweep.

- mark_removed_col:

  Metadata column marking cells removed by filtering.

- score_annotations:

  Extra continuous metadata columns drawn as heatmap annotations.

- read_depth:

  Add panels coloured by `nCount_gene`.

- score_annotation_hues:

  Named colours for the score annotations.

## Value

The output PDF path, or `NA_character_` for an `NA` input.

## See also

Other heatmaps and clone trees:
[`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md),
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md),
[`make_rb_scna_ideograms()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms.md),
[`numeric_col_fun()`](https://whtns.github.io/numbatHelpers/reference/numeric_col_fun.md),
[`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md),
[`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md),
[`plot_numbat_w_phylo()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_w_phylo.md),
[`plot_seu_marker_heatmap_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna.md),
[`plot_seu_marker_heatmap_by_scna_ara()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna_ara.md),
[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md),
[`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md)
