# Volcano plot of a clone comparison

Draws an EnhancedVolcano plot of a differential-expression table,
optionally coloured by chromosome.

## Usage

``` r
make_volcano_plots(
  myres,
  mysubtitle,
  sample_id,
  color_by_chrom = TRUE,
  force_genes = c("MYCN")
)
```

## Arguments

- myres:

  Differential-expression table with `chr`, `clone_comparison` and
  `diffex_comparison` columns, gene symbols as row names.

- mysubtitle:

  Plot subtitle.

- sample_id:

  Sample identifier (e.g. `"SRX10264523"`).

- color_by_chrom:

  Colour points by chromosome.

- force_genes:

  Genes always labelled.

## Value

A ggplot.

## See also

Other differential expression:
[`clone_diff_per_cluster()`](https://whtns.github.io/numbatHelpers/reference/clone_diff_per_cluster.md),
[`find_diffex_bw_clones_for_each_cluster()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster.md),
[`find_diffex_bw_clones_for_each_cluster_integrated()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster_integrated.md),
[`find_diffex_bw_divergent_clusters()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_divergent_clusters.md),
[`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md),
[`plot_gene_clone_trend()`](https://whtns.github.io/numbatHelpers/reference/plot_gene_clone_trend.md)
