# Clone differential expression within each cluster of one sample

Like
[`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md),
but runs each clone comparison separately inside every cluster, so
expression differences driven by cluster composition are separated from
differences within a cell state. Writes the combined table to CSV.

## Usage

``` r
find_diffex_bw_clones_for_each_cluster(
  seu_path,
  numbat_rds_files,
  large_clone_comparisons,
  cluster_dictionary,
  location = "cis",
  scna_of_interest = NULL,
  group.by = "SCT_snn_res.0.6"
)
```

## Arguments

- seu_path:

  Path to the sample's Seurat `.rds`.

- numbat_rds_files:

  Character vector of numbat `.rds` paths for the cohort.

- large_clone_comparisons:

  Per-sample named list of comparisons such as `"2_v_1_1q+" = c("1b")`.

- cluster_dictionary:

  Per-sample cluster dictionary (see
  [`read_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_dictionary.md)).

- location:

  `"cis"` (genes inside the segments), `"trans"` or `"all"`.

- scna_of_interest:

  If set (e.g. `"1q"`), only comparisons for that SCNA.

- group.by:

  Cluster column used to build `clusters` when the object does not
  already carry it (default "SCT_snn_res.0.6", the resolution the rest
  of the figure pipeline keys on).

## Value

Path to the diffex CSV, or `NA_character_` when the sample has nothing
to compare (no numbat run, no clone comparisons, or no usable clusters).

## See also

Other differential expression:
[`clone_diff_per_cluster()`](https://whtns.github.io/numbatHelpers/reference/clone_diff_per_cluster.md),
[`find_diffex_bw_clones_for_each_cluster_integrated()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_clones_for_each_cluster_integrated.md),
[`find_diffex_bw_divergent_clusters()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_bw_divergent_clusters.md),
[`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md),
[`make_volcano_plots()`](https://whtns.github.io/numbatHelpers/reference/make_volcano_plots.md),
[`plot_gene_clone_trend()`](https://whtns.github.io/numbatHelpers/reference/plot_gene_clone_trend.md)
