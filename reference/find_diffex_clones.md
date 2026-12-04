# Differential expression between related clones of one sample

For each comparison in `large_clone_comparisons[[sample_id]]` whose two
clones are parent and child in numbat's clone tree, runs
[`make_clone_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_clone_comparison.md)
on the genes in `location`. Comparisons that fail are dropped.

## Usage

``` r
find_diffex_clones(
  seu_path,
  numbat_rds_files,
  large_clone_comparisons,
  location = "cis"
)
```

## Arguments

- seu_path:

  Path to the sample's Seurat `.rds` (filtered or low-hypoxia object).

- numbat_rds_files:

  Character vector of numbat `.rds` paths for the cohort; the one
  matching the sample's accession is used.

- large_clone_comparisons:

  Per-sample named list of comparisons such as `"2_v_1_1q+" = c("1b")`
  (comparison name to segment ids).

- location:

  `"cis"` (genes inside the segments), `"trans"` or `"all"`.

## Value

A named list of differential-expression tables, one per comparison.
Empty (with a warning) if the sample has no numbat result, and empty
without a warning if it has no comparisons.

## See also

Other differential expression:
[`clone_diff_per_cluster()`](https://whtns.github.io/numbatHelpers/reference/clone_diff_per_cluster.md),
[`find_diffex_bw_clones_for_each_cluster()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster.md),
[`find_diffex_bw_clones_for_each_cluster_integrated()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster_integrated.md),
[`find_diffex_bw_divergent_clusters()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_divergent_clusters.md),
[`make_volcano_plots()`](https://whtns.github.io/numbatHelpers/reference/make_volcano_plots.md),
[`plot_gene_clone_trend()`](https://whtns.github.io/numbatHelpers/reference/plot_gene_clone_trend.md)

## Examples

``` r
if (FALSE) { # \dontrun{
find_diffex_clones(
  "output/seurat/SRX10264523_filtered_seu.rds",
  retrieve_numbat_rds_files("output/numbat_sridhar"),
  large_clone_comparisons = list(SRX10264523 = list("2_v_1_1q+" = "1b")),
  location = "cis"
)
} # }
```
