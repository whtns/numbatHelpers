# Path of the object with a given hash

Looks up `hash` in the `hashes` table and returns the most recent file
path.

## Usage

``` r
read_seu_path(hash = NULL, sqlite_path = "batch_hashes.sqlite")
```

## Arguments

- hash:

  Cell-set hash (see
  [`add_hash_metadata()`](https://whtns.github.io/numbatHelpers/reference/add_hash_metadata.md)).

- sqlite_path:

  Path to the project SQLite database (`batch_hashes.sqlite`).

## Value

A file path (character).

## See also

Other database helpers:
[`add_hash_metadata()`](https://whtns.github.io/numbatHelpers/reference/add_hash_metadata.md),
[`encode_cluster_order_to_hash_table()`](https://whtns.github.io/numbatHelpers/reference/encode_cluster_order_to_hash_table.md),
[`make_filepaths_unique_in_hashes_table()`](https://whtns.github.io/numbatHelpers/reference/make_filepaths_unique_in_hashes_table.md),
[`read_batch_hashes()`](https://whtns.github.io/numbatHelpers/reference/read_batch_hashes.md),
[`read_cluster_orders_table()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_orders_table.md),
[`read_seu_hash()`](https://whtns.github.io/numbatHelpers/reference/read_seu_hash.md)
