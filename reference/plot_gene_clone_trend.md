# Gene expression by cluster-clone group

Jitter plot of each gene across the `cluster_clone` groups.

## Usage

``` r
plot_gene_clone_trend(seu, mygenes = c("CRABP2", "MEG3"))
```

## Arguments

- seu:

  A Seurat object.

- mygenes:

  Character vector of gene symbols.

## Value

A ggplot.

## See also

Other differential expression:
[`clone_diff_per_cluster()`](https://whtns.github.io/numbatHelpers/reference/clone_diff_per_cluster.md),
[`find_diffex_bw_clones_for_each_cluster()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster.md),
[`find_diffex_bw_clones_for_each_cluster_integrated()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster_integrated.md),
[`find_diffex_bw_divergent_clusters()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_divergent_clusters.md),
[`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md),
[`make_volcano_plots()`](https://whtns.github.io/numbatHelpers/reference/make_volcano_plots.md)
