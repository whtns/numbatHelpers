# Clone differential expression within each cluster of an integrated object

For each cluster of an integrated object, runs the clone comparisons in
`clone_comparisons` against the numbat results of `kept_samples`.

## Usage

``` r
find_diffex_bw_clones_for_each_cluster_integrated(
  seu_path,
  kept_samples = c("SRX11133594", "SRX11133593", "SRX11133592"),
  clone_comparisons = list(`2_v_1_16q-` = c("16c", "16b"), `3_v_2_1q+` = c("1b")),
  location = "cis",
  scna_of_interest = "1q"
)
```

## Arguments

- seu_path:

  Path to a Seurat object saved as `.rds` (typically
  `*_filtered_seu.rds`).

- kept_samples:

  Accessions to keep; `NULL` keeps all.

- clone_comparisons:

  Named list of comparisons, each a vector of segment ids.

- location:

  Which genes to test: `"cis"` (inside the SCNA), `"trans"` or `"all"`.

- scna_of_interest:

  SCNA (e.g. `"1q"`, `"16q"`) whose clone comparison is used.

## Value

A nested list of differential-expression tables (cluster, then
comparison).

## See also

Other differential expression:
[`clone_diff_per_cluster()`](https://whtns.github.io/numbatHelpers/reference/clone_diff_per_cluster.md),
[`find_diffex_bw_clones_for_each_cluster()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster.md),
[`find_diffex_bw_divergent_clusters()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_divergent_clusters.md),
[`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md),
[`make_volcano_plots()`](https://whtns.github.io/numbatHelpers/reference/make_volcano_plots.md),
[`plot_gene_clone_trend()`](https://whtns.github.io/numbatHelpers/reference/plot_gene_clone_trend.md)
