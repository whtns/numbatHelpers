# Hash a Seurat object's cells and record it in the project database

Computes a digest of the cell barcodes, stores it in `seu$hash`, writes
the object to `filepath` and records `(filepath, hash, n_cells)` in the
`hashes` table.

## Usage

``` r
add_hash_metadata(
  filepath = NULL,
  seu = NULL,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- filepath:

  Path to save (or read) the object. If `NULL`,
  `output/seurat/<hash>_seu.rds`.

- seu:

  A Seurat object; if `NULL` it is read from `filepath`.

- sqlite_path:

  Path to the project SQLite database (`batch_hashes.sqlite`).

## Value

The path the object was saved to.

## See also

Other database helpers:
[`encode_cluster_order_to_hash_table()`](https://whtns.github.io/numbatHelpers/reference/encode_cluster_order_to_hash_table.md),
[`make_filepaths_unique_in_hashes_table()`](https://whtns.github.io/numbatHelpers/reference/make_filepaths_unique_in_hashes_table.md),
[`read_batch_hashes()`](https://whtns.github.io/numbatHelpers/reference/read_batch_hashes.md),
[`read_cluster_orders_table()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_orders_table.md),
[`read_seu_hash()`](https://whtns.github.io/numbatHelpers/reference/read_seu_hash.md),
[`read_seu_path()`](https://whtns.github.io/numbatHelpers/reference/read_seu_path.md)
