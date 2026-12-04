# Clone comparisons within one cluster of an integrated object

Subsets `seu` to one cluster and runs
[`make_clone_comparison_integrated()`](https://whtns.github.io/numbatHelpers/reference/make_clone_comparison_integrated.md)
for each comparison. It reads `clone_comparisons`, `mynbs` and
`location` from the calling environment, so it only works as the
per-cluster helper of
[`find_diffex_bw_clones_for_each_cluster_integrated()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster_integrated.md).

## Usage

``` r
clone_diff_per_cluster(cluster_for_diffex, seu, group.by)
```

## Arguments

- cluster_for_diffex:

  Cluster (value of `seu$clusters`) to test.

- seu:

  Integrated Seurat object with `clusters` and `clone_opt`.

- group.by:

  Unused; kept for compatibility.

## Value

A list of differential-expression tables, one per comparison.

## See also

Other differential expression:
[`find_diffex_bw_clones_for_each_cluster()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster.md),
[`find_diffex_bw_clones_for_each_cluster_integrated()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster_integrated.md),
[`find_diffex_bw_divergent_clusters()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_divergent_clusters.md),
[`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md),
[`make_volcano_plots()`](https://whtns.github.io/numbatHelpers/reference/make_volcano_plots.md),
[`plot_gene_clone_trend()`](https://whtns.github.io/numbatHelpers/reference/plot_gene_clone_trend.md)
