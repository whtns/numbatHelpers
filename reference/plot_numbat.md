# numbat heatmap without the phylogeny

Draws numbat's phylo heatmap (without the tree) with a clone annotation
bar. The numbat object is copied first, so the caller's object is not
modified.

## Usage

``` r
plot_numbat(
  nb,
  myseu,
  myannot,
  mytitle,
  sort_by = "clone_opt",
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

- sort_by:

  Annotation column used to order cells.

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
[`plot_numbat_w_phylo()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_w_phylo.md),
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md),
[`plot_seu_marker_heatmap_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna.md),
[`plot_seu_marker_heatmap_by_scna_ara()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna_ara.md),
[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md),
[`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md)
