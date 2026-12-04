# Export the paper cluster orders as one wide row per integration (for review)

Export the paper cluster orders as one wide row per integration (for
review)

## Usage

``` r
export_paper_cluster_orders(
  path = "results/paper_cluster_orders.csv",
  scnas = c("1q", "16q", "2p", "6p"),
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- path:

  Output CSV, in the data/scna_cluster_order.csv layout

- scnas:

  Integrations to export

- sqlite_path:

  Hash database

## Value

path
