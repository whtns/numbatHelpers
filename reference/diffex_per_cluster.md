# Perform differential expression analysis

Perform differential expression analysis

## Usage

``` r
diffex_per_cluster(
  seu,
  ident_1 = "w_scna",
  ident_2 = "wo_scna",
  mycluster = "g1_1",
  segments = NULL
)
```

## Arguments

- seu:

  Seurat object

- ident_1:

  Cell identities or groups

- ident_2:

  Cell identities or groups

- mycluster:

  Cluster information

- segments:

  Parameter for segments

## Value

Differential expression results
