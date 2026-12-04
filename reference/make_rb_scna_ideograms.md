# Karyogram of numbat SCNAs for one tumour

Draws the tumour's numbat segments (optionally dropping uncertain ones)
on an hg38 karyogram and writes
`results/karyograms/<id><suffix>_karyogram.pdf`.

## Usage

``` r
make_rb_scna_ideograms(
  nb_path,
  midline_threshold = 0.4,
  suffix = "",
  filter_midline = TRUE
)
```

## Arguments

- nb_path:

  Path to a numbat `.rds`.

- midline_threshold:

  Segments with more than this fraction of cells at posterior 0.3-0.7
  are dropped.

- suffix:

  Suffix added to output file names.

- filter_midline:

  If `TRUE`, drop segments failing `midline_threshold`.

## Value

The output PDF path.

## See also

Other heatmaps and clone trees:
[`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md),
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md),
[`numeric_col_fun()`](https://whtns.github.io/numbatHelpers/reference/numeric_col_fun.md),
[`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md),
[`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md),
[`plot_numbat_w_phylo()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_w_phylo.md),
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md),
[`plot_seu_marker_heatmap_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna.md),
[`plot_seu_marker_heatmap_by_scna_ara()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna_ara.md),
[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md),
[`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md)
