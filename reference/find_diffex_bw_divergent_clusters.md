# Differential expression between two divergent clusters

Runs
[`make_cluster_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_cluster_comparison.md)
for each clone comparison of the tumour whose clones are present in
`seu`.

## Usage

``` r
find_diffex_bw_divergent_clusters(
  sample_id,
  tumor_id,
  seu,
  mynb,
  to_SCT_snn_res. = "SCT_snn_res.1",
  to_clust = c("1", "10"),
  clone_comparisons
)
```

## Arguments

- sample_id:

  Sample identifier (e.g. `"SRX10264523"`).

- tumor_id:

  Tumour accession (e.g. `"SRX10264523"`).

- seu:

  A Seurat object.

- mynb:

  A numbat result object.

- to_SCT_snn_res.:

  Clustering column holding `to_clust`.

- to_clust:

  The two clusters to compare.

- clone_comparisons:

  Named list (per sample) of clone comparisons such as `"2_v_1_1q+"`.

## Value

A list of differential-expression results, one per comparison.

## See also

Other differential expression:
[`clone_diff_per_cluster()`](https://whtns.github.io/numbatHelpers/reference/clone_diff_per_cluster.md),
[`find_diffex_bw_clones_for_each_cluster()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster.md),
[`find_diffex_bw_clones_for_each_cluster_integrated()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster_integrated.md),
[`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md),
[`make_volcano_plots()`](https://whtns.github.io/numbatHelpers/reference/make_volcano_plots.md),
[`plot_gene_clone_trend()`](https://whtns.github.io/numbatHelpers/reference/plot_gene_clone_trend.md)
