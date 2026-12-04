# Perform differential expression analysis

Perform differential expression analysis

## Usage

``` r
find_diffex_bw_clusters_for_each_clone(
  numbat_rds_file,
  cluster_dictionary,
  ident.1 = "G2M",
  ident.2 = "cone"
)
```

## Arguments

- numbat_rds_file:

  File path

- cluster_dictionary:

  Cluster information

- ident.1:

  Cell identities or groups

- ident.2:

  Cell identities or groups

## Value

ggplot2 plot object
