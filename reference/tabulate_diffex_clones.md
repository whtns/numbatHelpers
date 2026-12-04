# Perform differential expression analysis

Perform differential expression analysis

## Usage

``` r
tabulate_diffex_clones(
  cluster_diffex_clones,
  cluster_xlsx = "results/diffex_bw_clones_per_cluster_large.xlsx",
  cluster_by_chr_xlsx = "results/diffex_bw_clones_per_cluster_large_by_chr.xlsx",
  total_diffex_clones,
  total_xlsx = "results/straight_diffex_bw_clones_large.xlsx",
  total_by_chr_xlsx = "results/straight_diffex_bw_clones_large_by_chr.xlsx"
)
```

## Arguments

- cluster_diffex_clones:

  Cluster information

- cluster_xlsx:

  Cluster information

- cluster_by_chr_xlsx:

  Cluster information

- total_diffex_clones:

  Parameter for total diffex clones

- total_xlsx:

  Character string (default:
  "results/straight_diffex_bw_clones_large.xlsx")

- total_by_chr_xlsx:

  Character string (default:
  "results/straight_diffex_bw_clones_large_by_chr.xlsx")

## Value

Differential expression results
