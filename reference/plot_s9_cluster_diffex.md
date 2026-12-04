# Bubble pages and tables for the per-tumor within-cluster S9 diffex

One page per S9 page; columns = pair x cluster; cis and outside-cis
panels.

## Usage

``` r
plot_s9_cluster_diffex(
  diffex_paths,
  pairs,
  out_prefix = "doc/external_figures_and_tables/Fig_S9_cluster_diffex_t1e5",
  xlsx = "results/fig_s9_t1e5/cluster_diffex/fig_s9_cluster_diffex.xlsx",
  n_genes = 40
)
```

## Arguments

- diffex_paths:

  Output of s9_within_cluster_diffex() (all branches)

- pairs:

  Output of read_s9_pairs()

- out_prefix:

  PDF/PNG prefix

- xlsx:

  Summary workbook

- n_genes:

  Genes shown per comparison.

## Value

Paths written
