# Supplementary table S3: per-sample cluster summary

Supplementary table S3: per-sample cluster summary

## Usage

``` r
make_table_s03(
  cluster_dictionary,
  table_path = "results/table_s03.csv",
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- cluster_dictionary:

  Cluster information

- table_path:

  File path

- sqlite_path:

  Path to Seurat metadata SQLite database

## Value

The output CSV path.
