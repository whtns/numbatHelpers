# Perform differential expression analysis

Perform differential expression analysis

## Usage

``` r
find_diffex_from_clustree(
  to_SCT_snn_res. = 1,
  to_clust = "1_10",
  sample_id,
  tumor_id,
  seu,
  mynb,
  ...
)
```

## Arguments

- to_SCT_snn_res.:

  Parameter for to SCT snn res.

- to_clust:

  Character string (default: "1_10")

- sample_id:

  Parameter for sample id

- tumor_id:

  Parameter for tumor id

- seu:

  Seurat object

- mynb:

  Numbat object

- ...:

  Additional arguments passed to other functions

## Value

ggplot2 plot object
