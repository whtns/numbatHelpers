# Chi-squared test of clone composition across daughter clusters

Chi-squared test of clone composition across daughter clusters

## Usage

``` r
chi_sq_daughter_clusters(
  seu,
  daughter_clusters,
  resolution,
  from_clust,
  assay = "SCT"
)
```

## Arguments

- seu:

  Seurat object

- daughter_clusters:

  Cluster information

- resolution:

  Parameter for resolution

- from_clust:

  Parameter for from clust

- assay:

  Character string (default: "SCT")

## Value

A table of chi-squared test results.
