# Plot numbat's clone tree for the cells of an object

Draws numbat's mutation history (clone tree), restricted to the clones
present in `clone_df`, with edges relabelled by SCNA names from
`clone_simplifications`. The numbat object is copied first, so the
caller's object is not modified.

## Usage

``` r
plot_clone_tree(
  clone_df,
  tumor_id,
  nb_path,
  clone_simplifications = NULL,
  sample_id = NULL,
  show_distance = FALSE,
  ...
)
```

## Arguments

- clone_df:

  A data frame with `cell` and `clone_opt`, or a Seurat object (its
  metadata is used).

- tumor_id:

  Tumour accession; picks `clone_simplifications[[tumor_id]]` and titles
  the plot when `sample_id` is `NULL`.

- nb_path:

  Path to a `*_numbat.rds`, or a numbat object (R6) already in memory.

- clone_simplifications:

  Named list mapping SCNA labels to numbat segment ids (as from
  [`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md)),
  either for this tumour or a per-tumour list of them; `NULL` keeps
  numbat's segment ids.

- sample_id:

  Plot title; defaults to `tumor_id`.

- show_distance:

  If `TRUE`, scale edges by the number of events.

- ...:

  Passed to numbat's `plot_mut_history()`.

## Value

A ggplot, or `NULL` (with a warning) if `clone_df` has no `clone_opt`.

## See also

Other heatmaps and clone trees:
[`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md),
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md),
[`make_rb_scna_ideograms()`](https://whtns.github.io/numbatHelpers/reference/make_rb_scna_ideograms.md),
[`numeric_col_fun()`](https://whtns.github.io/numbatHelpers/reference/numeric_col_fun.md),
[`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md),
[`plot_numbat_w_phylo()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_w_phylo.md),
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md),
[`plot_seu_marker_heatmap_by_scna()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna.md),
[`plot_seu_marker_heatmap_by_scna_ara()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_by_scna_ara.md),
[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md),
[`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md)

## Examples

``` r
if (FALSE) { # \dontrun{
seu <- readRDS("output/seurat/SRX10264523_filtered_seu.rds")
nb_file <- "output/numbat_sridhar/SRX10264523_numbat.rds"
plot_clone_tree(seu, "SRX10264523", nb_file,
                clone_simplifications = compute_clone_simplifications(nb_file))
} # }
```
