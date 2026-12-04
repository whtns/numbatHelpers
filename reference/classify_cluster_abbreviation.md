# Classify a single cluster's abbreviation from its ranked marker genes

Classify a single cluster's abbreviation from its ranked marker genes

## Usage

``` r
classify_cluster_abbreviation(top_genes, malat1_rank_max = 5, top_n = 10)
```

## Arguments

- top_genes:

  Character vector of marker gene symbols, ordered by marker rank (rank
  1 first).

- malat1_rank_max:

  Integer; MALAT1 must appear at or above this rank to label the cluster
  "MALAT1" (default 5).

- top_n:

  Integer window used for the program (G2M/HSP/cone/rod) rules (default
  10).

## Value

A list with `abbrev`, `rule`, and `matched` (comma-separated matched
genes).
