# Perform differential expression analysis

Perform differential expression analysis

## Usage

``` r
heatmap_from_cluster_diffex(
  seu,
  enrichments,
  diffexes,
  myset = "HALLMARK_E2F_TARGETS",
  mycomparison = "g1_6 v. g1_0"
)
```

## Arguments

- seu:

  Seurat object

- enrichments:

  Parameter for enrichments

- diffexes:

  Parameter for diffexes

- myset:

  Character string (default: "HALLMARK_E2F_TARGETS")

- mycomparison:

  Character string (default: "g1_6 v. g1_0")

## Value

Differential expression results
