# Clustree panel for a collage

Builds a `clustree::clustree()` plot of the clustering-resolution sweep
stored in the object's metadata, so a collage pinned to one resolution
still shows how its clusters split and merge across the sweep.

## Usage

``` r
.build_clustree_panel(seu, assay = "SCT", node_colour_col = NULL)
```

## Arguments

- seu:

  A Seurat object.

- assay:

  Assay whose `<assay>_snn_res.*` columns are the fallback sweep.

- node_colour_col:

  Optional metadata column used to colour clustree nodes.

## Value

A ggplot, or `NULL` when fewer than two resolution columns exist or
clustree fails – the collage then simply omits the band.

## Details

Prefers `clustree_res.*` columns when a caller has stashed the sweep
there. The collage builders overwrite `SCT_snn_res.0.6` with whichever
resolution is being plotted (that is the column
[`dummy_cluster_order()`](https://whtns.github.io/numbatHelpers/reference/dummy_cluster_order.md)
and `group.by` key on), so the `<assay>_snn_res.*` columns no longer
describe a monotone sweep and a tree built from them would mislabel its
levels.
