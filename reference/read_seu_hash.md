# Read rows of the hashes table

Returns the `hashes` rows for `filepath`, or all rows.

## Usage

``` r
read_seu_hash(sqlite_path = "batch_hashes.sqlite", filepath = NULL)
```

## Arguments

- sqlite_path:

  Path to the project SQLite database (`batch_hashes.sqlite`).

- filepath:

  Path of the Seurat `.rds` file.

## Value

A data frame.

## See also

Other database helpers:
[`add_hash_metadata()`](https://whtns.github.io/numbatHelpers/reference/add_hash_metadata.md),
[`encode_cluster_order_to_hash_table()`](https://whtns.github.io/numbatHelpers/reference/encode_cluster_order_to_hash_table.md),
[`make_filepaths_unique_in_hashes_table()`](https://whtns.github.io/numbatHelpers/reference/make_filepaths_unique_in_hashes_table.md),
[`read_batch_hashes()`](https://whtns.github.io/numbatHelpers/reference/read_batch_hashes.md),
[`read_cluster_orders_table()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_orders_table.md),
[`read_seu_path()`](https://whtns.github.io/numbatHelpers/reference/read_seu_path.md)
