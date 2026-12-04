# Store cluster orders in the project database

Writes each cluster order as JSON into the `cluster_orders` table,
replacing existing rows.

## Usage

``` r
encode_cluster_order_to_hash_table(
  cluster_orders,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- cluster_orders:

  Named list of cluster orders keyed by file name.

- sqlite_path:

  Path to the project SQLite database (`batch_hashes.sqlite`).

## Value

Called for its side effect; returns `NULL` invisibly.

## See also

Other database helpers:
[`add_hash_metadata()`](https://whtns.github.io/numbatHelpers/reference/add_hash_metadata.md),
[`make_filepaths_unique_in_hashes_table()`](https://whtns.github.io/numbatHelpers/reference/make_filepaths_unique_in_hashes_table.md),
[`read_batch_hashes()`](https://whtns.github.io/numbatHelpers/reference/read_batch_hashes.md),
[`read_cluster_orders_table()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_orders_table.md),
[`read_seu_hash()`](https://whtns.github.io/numbatHelpers/reference/read_seu_hash.md),
[`read_seu_path()`](https://whtns.github.io/numbatHelpers/reference/read_seu_path.md)
