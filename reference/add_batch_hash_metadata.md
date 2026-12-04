# Add batch hash metadata column

Add batch hash metadata column

## Usage

``` r
add_batch_hash_metadata(
  filepath = NULL,
  seu = NULL,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- filepath:

  Path to save the Seurat object RDS; auto-generated from hash if NULL

- seu:

  Seurat object with a 'batch' metadata column

- sqlite_path:

  Path to the SQLite database file

## Value

Character string: the filepath where the Seurat object was saved
