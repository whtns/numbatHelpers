# plot distribution of clones across clusters

plot distribution of clones across clusters

## Usage

``` r
plot_distribution_of_clones_across_clusters(
  seu,
  seu_name,
  var_x = "scna",
  var_y = "SCT_snn_res.0.6",
  plot_type = c("both", "clone", "cluster"),
  avg_line = NULL,
  signif = FALSE,
  signif_min_cells = 20,
  integrated = FALSE,
  reverse_fill = FALSE,
  fill_colors = NULL
)
```

## Arguments

- seu:

  A Seurat object.

- seu_name:

  Title (usually the sample id).

- var_x:

  Metadata column for the clones (x axis).

- var_y:

  Metadata column for the clusters.

- plot_type:

  `"both"`, `"clone"` or `"cluster"`: which way round to draw the
  proportions.

- avg_line:

  Optional value drawn as a reference line.

- signif:

  Annotate each `var_y` bar with the significance of its `var_x`
  composition against all other cells (Fisher's exact; Monte Carlo when
  more than two `var_x` groups; BH-adjusted across the tested bars in
  this panel only). The mark rides in the axis label, since
  `position = "fill"` bars leave no headroom. The full table is attached
  to the returned plot as `attr(., "enrichment_stats")`.

- signif_min_cells:

  Bars with fewer cells than this are not tested and are labelled
  `(n<min)`, so an absent star is never mistaken for a non-significant
  one (default 20). Ignored when `signif = FALSE`.

- integrated:

  If `TRUE`, treat `seu` as an integrated object.

- reverse_fill:

  Reverse the stacking order of the bars.

- fill_colors:

  Named colour vector for the `var_x` fill of the clone panel (names =
  `var_x` levels). Supply this when `var_x` is a relabelling of the
  clones so the bars carry the SAME colours as the UMAP / heatmap clone
  annotation; without it ggplot re-derives the hue palette from
  `var_x`'s own level order, which flips the colours whenever that order
  differs from the clone factor's. `NULL` (default) keeps the default
  discrete scale.
