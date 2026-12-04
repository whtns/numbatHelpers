# Read the cell-state labels of one paper integration from sqlite

Read the cell-state labels of one paper integration from sqlite

## Usage

``` r
read_paper_cluster_order(scna, sqlite_path = "batch_hashes.sqlite")
```

## Arguments

- scna:

  "1q", "2p", "6p" or "16q"

- sqlite_path:

  Hash database

## Value

A data frame with resolution, phase (factor, state vocabulary order) and
clusters, one row per cluster in display order
