# Batch hashes of a stored object

Looks up `filepath` in the `hashes` table, reads it and returns its
unique `batch_hash` values.

## Usage

``` r
read_batch_hashes(filepath = NULL, sqlite_path = "batch_hashes.sqlite")
```

## Arguments

- filepath:

  Path of the Seurat `.rds` file.

- sqlite_path:

  Path to the project SQLite database (`batch_hashes.sqlite`).

## Value

A character vector, or `NULL` if `filepath` is `NULL`.

## See also

Other database helpers:
[`add_hash_metadata()`](https://whtns.github.io/numbatHelpers/reference/add_hash_metadata.md),
[`encode_cluster_order_to_hash_table()`](https://whtns.github.io/numbatHelpers/reference/encode_cluster_order_to_hash_table.md),
[`make_filepaths_unique_in_hashes_table()`](https://whtns.github.io/numbatHelpers/reference/make_filepaths_unique_in_hashes_table.md),
[`read_cluster_orders_table()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_orders_table.md),
[`read_seu_hash()`](https://whtns.github.io/numbatHelpers/reference/read_seu_hash.md),
[`read_seu_path()`](https://whtns.github.io/numbatHelpers/reference/read_seu_path.md)
