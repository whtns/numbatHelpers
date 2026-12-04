# Read stored cluster orders

Reads the `cluster_orders` table, optionally for one file or one hash.
Returns an empty list (or data frame) if the table does not exist.

## Usage

``` r
read_cluster_orders_table(
  sqlite_path = "batch_hashes.sqlite",
  file_id = NULL,
  hash = NULL,
  as_list = TRUE
)
```

## Arguments

- sqlite_path:

  Path to the project SQLite database (`batch_hashes.sqlite`).

- file_id:

  File name to look up.

- hash:

  Cell-set hash to look up (via the `hashes` table).

- as_list:

  Return a list of parsed orders rather than the raw table.

## Value

A named list of cluster orders (or a data frame if `as_list = FALSE`).

## See also

Other database helpers:
[`add_hash_metadata()`](https://whtns.github.io/numbatHelpers/reference/add_hash_metadata.md),
[`encode_cluster_order_to_hash_table()`](https://whtns.github.io/numbatHelpers/reference/encode_cluster_order_to_hash_table.md),
[`make_filepaths_unique_in_hashes_table()`](https://whtns.github.io/numbatHelpers/reference/make_filepaths_unique_in_hashes_table.md),
[`read_batch_hashes()`](https://whtns.github.io/numbatHelpers/reference/read_batch_hashes.md),
[`read_seu_hash()`](https://whtns.github.io/numbatHelpers/reference/read_seu_hash.md),
[`read_seu_path()`](https://whtns.github.io/numbatHelpers/reference/read_seu_path.md)
