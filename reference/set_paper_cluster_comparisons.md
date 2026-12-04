# Write / read the Fig. S20 cluster comparisons (table paper_cluster_comparisons)

Write / read the Fig. S20 cluster comparisons (table
paper_cluster_comparisons)

## Usage

``` r
set_paper_cluster_comparisons(comparisons, sqlite_path = "batch_hashes.sqlite")

read_paper_cluster_comparisons(sqlite_path = "batch_hashes.sqlite")
```

## Arguments

- comparisons:

  Data frame with columns ident.1, ident.2 (`clusters` levels of the
  annotated 1q integration, e.g. "g1_7"); replaces the stored rows

- sqlite_path:

  Hash database
