# Save the clone tree of one sample to PDF

Finds the sample's numbat result among `nb_paths` (by accession), draws
the clone tree with
[`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md)
and saves it under `results/`. Returns `NA` (with a warning) when the
sample has no numbat result or no clone calls.

## Usage

``` r
save_clone_tree_from_path(
  seu_path,
  nb_paths,
  clone_simplifications,
  label = "_clone_tree",
  ...
)
```

## Arguments

- seu_path:

  Path to the sample's Seurat `.rds`; only its file name is used, for
  the sample id. `NA` returns `NA`.

- nb_paths:

  Character vector of numbat `.rds` paths for the cohort.

- clone_simplifications:

  Per-sample named list mapping SCNA labels to numbat segment ids (see
  [`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md)).

- label:

  Text inserted into the output file name.

- ...:

  Passed to
  [`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md).

## Value

The PDF path, or `NA_character_`.

## See also

Other heatmaps and clone trees:
[`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md),
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md),
[`make_rb_scna_ideograms()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms.md),
[`numeric_col_fun()`](https://whtns.github.io/numbatHelpers/reference/numeric_col_fun.md),
[`plot_clone_tree()`](https://whtns.github.io/numbatHelpers/reference/plot_clone_tree.md),
[`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md),
[`plot_numbat_w_phylo()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_w_phylo.md),
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md),
[`plot_seu_marker_heatmap_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna.md),
[`plot_seu_marker_heatmap_by_scna_ara()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna_ara.md),
[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md)
