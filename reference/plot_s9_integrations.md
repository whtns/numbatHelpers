# Pages and tables for the S9 clone-pair integrations

One page per group: UMAPs (cluster, clone, tumor), per-tumor cluster
composition by clone, pseudobulk cis / outside-cis bubbles by cluster,
and per-tumor recurrence.

## Usage

``` r
plot_s9_integrations(
  diffex_paths,
  groups,
  out_prefix = "doc/external_figures_and_tables/Fig_S9_integrations_t1e5",
  xlsx = "results/fig_s9_t1e5/integrated/fig_s9_integrations.xlsx",
  n_genes = 40
)
```

## Arguments

- diffex_paths:

  Output of s9_integrated_cluster_diffex() (all branches)

- groups:

  Output of make_s9_integration_groups()

- out_prefix:

  PDF/PNG prefix

- xlsx:

  Summary workbook

- n_genes:

  Genes shown per comparison.

## Value

Paths written
