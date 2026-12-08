# Per-cell CNV posterior along each segment

Plots each cell's CNV posterior (`p_cnv`) per segment, coloured by CNV
state, with the clone as a tile strip.

## Usage

``` r
plot_variability_at_SCNA(phylo_plot_output, chrom = "1", p_min = 0.9)
```

## Arguments

- phylo_plot_output:

  Per-cell, per-segment table (numbat `joint_post` joined with
  `clone_opt`), with a `cell_index` column giving each cell's position
  on the x axis.

- chrom:

  Chromosome to show.

- p_min:

  Posterior threshold line.

## Value

A ggplot.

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
[`save_clone_tree_from_path()`](https://whtns.github.io/numbatHelpers/reference/save_clone_tree_from_path.md)

## Examples

``` r
nb <- readRDS(numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds"))

# order cells by clone, then by mean posterior
cp <- nb$clone_post[order(nb$clone_post$clone_opt, nb$clone_post$p_cnv), ]
d <- merge(nb$joint_post, cp[, c("cell", "clone_opt")], by = "cell")
d$cell_index <- match(d$cell, cp$cell)

plot_variability_at_SCNA(d[d$seg %in% c("1a", "7b", "16a", "21a"), ])
```
