# Heatmap of cluster marker genes with subtype scores

Scores the gene lists as modules, picks the top presto markers per
cluster that are in `common_genes`, and draws a ComplexHeatmap.

## Usage

``` r
heatmap_marker_genes(
  seu_path,
  common_genes,
  gene_lists,
  label = "",
  sample_id = NULL,
  marker_col = "SCT_snn_res.0.4",
  group.by = c("SCT_snn_res.0.4", "scna", "subtype1", "subtype2"),
  col_arrangement = c("SCT_snn_res.0.4", "scna")
)
```

## Arguments

- seu_path:

  Path to a Seurat object saved as `.rds` (typically
  `*_filtered_seu.rds`).

- common_genes:

  Data frame with a `Gene.Name` column (and optionally `mp`) of genes to
  consider.

- gene_lists:

  Named list of gene-symbol vectors (one module score per element).

- label:

  Text inserted into the output file name.

- sample_id:

  Sample identifier (e.g. `"SRX10264523"`).

- marker_col:

  Name of the clustering whose markers are read from `seu@misc$markers`.

- group.by:

  Metadata column holding the cluster assignment.

- col_arrangement:

  Metadata columns used to order heatmap columns.

## Value

A ggplot (via ggplotify) of the heatmap.

## See also

Other heatmaps and clone trees:
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md),
[`make_rb_scna_ideograms()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms.md),
[`numeric_col_fun()`](https://whtns.github.io/numbatHelpers/reference/numeric_col_fun.md),
[`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md),
[`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md),
[`plot_numbat_w_phylo()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_w_phylo.md),
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md),
[`plot_seu_marker_heatmap_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna.md),
[`plot_seu_marker_heatmap_by_scna_ara()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna_ara.md),
[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md),
[`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md)
