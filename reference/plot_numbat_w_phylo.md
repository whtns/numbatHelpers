# numbat heatmap with the phylogeny

Like
[`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md)
but with the phylogeny shown.

## Usage

``` r
plot_numbat_w_phylo(
  nb,
  myseu,
  myannot,
  mytitle,
  show_segment_names_on_x = FALSE,
  ...
)
```

## Arguments

- nb:

  A numbat result object (R6).

- myseu:

  Seurat object of the same cells.

- myannot:

  Cell annotation data frame with `cell` and `clone_opt`.

- mytitle:

  Plot title.

- show_segment_names_on_x:

  If `TRUE`, label segments under the heatmap.

- ...:

  Passed to `nb$plot_phylo_heatmap()`.

## Value

A ggplot/patchwork.

## See also

Other heatmaps and clone trees:
[`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md),
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md),
[`make_rb_scna_ideograms()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms.md),
[`numeric_col_fun()`](https://whtns.github.io/numbatHelpers/reference/numeric_col_fun.md),
[`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md),
[`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md),
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md),
[`plot_seu_marker_heatmap_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna.md),
[`plot_seu_marker_heatmap_by_scna_ara()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna_ara.md),
[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md),
[`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md)
