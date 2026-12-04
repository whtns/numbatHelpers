# De-duplicate the hashes table

Keeps one row per hash in the `hashes` table of `batch_hashes.sqlite` in
the working directory.

## Usage

``` r
make_filepaths_unique_in_hashes_table()
```

## Value

Called for its side effect.

## See also

Other database helpers:
[`add_hash_metadata()`](https://whtns.github.io/numbatHelpers/reference/add_hash_metadata.md),
[`encode_cluster_order_to_hash_table()`](https://whtns.github.io/numbatHelpers/reference/encode_cluster_order_to_hash_table.md),
[`read_batch_hashes()`](https://whtns.github.io/numbatHelpers/reference/read_batch_hashes.md),
[`read_cluster_orders_table()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_orders_table.md),
[`read_seu_hash()`](https://whtns.github.io/numbatHelpers/reference/read_seu_hash.md),
[`read_seu_path()`](https://whtns.github.io/numbatHelpers/reference/read_seu_path.md)
