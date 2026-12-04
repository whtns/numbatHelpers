# Make numbat heatmaps from Seurat and numbat objects

Make numbat heatmaps from Seurat and numbat objects

## Usage

``` r
make_numbat_heatmaps(
  seu,
  numbat_rds_files,
  p_min = 0.9,
  line_width = 0.1,
  extension = "",
  midline_threshold = 0.4,
  show_segment_names_on_x = FALSE,
  numbat_rds_filtered_files = NULL,
  filter_midline = TRUE
)
```

## Arguments

- seu:

  Seurat object or file path to Seurat RDS

- numbat_rds_files:

  Numbat RDS file paths

- p_min:

  Minimum p value

- line_width:

  Line width for plots

- extension:

  File extension

- midline_threshold:

  Threshold for midline filtering

- show_segment_names_on_x:

  Show segment names on x-axis

- numbat_rds_filtered_files:

  Optional filtered numbat files

- filter_midline:

  Whether to apply midline segment filtering

## Value

Character vector with plot paths, or two `NA`s (with a warning) when no
numbat result matches the sample.

## See also

Other heatmaps and clone trees:
[`heatmap_marker_genes()`](https://whtns.github.io/numbatHelpers/reference/heatmap_marker_genes.md),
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

## Examples

``` r
if (FALSE) { # \dontrun{
# inside a targets pipeline, per filtered Seurat object:
nb_files <- retrieve_numbat_rds_files("output/numbat_sridhar")
make_numbat_heatmaps("output/seurat/SRX10264523_filtered_seu.rds", nb_files, p_min = 0.9)
} # }
```
