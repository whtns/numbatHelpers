# Read cached per-cell module scores for a Seurat object from the database

Read cached per-cell module scores for a Seurat object from the database

## Usage

``` r
read_cell_scores_from_db(
  filepath,
  cells = NULL,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- filepath:

  Path to the Seurat RDS file (key used by
  [`save_cell_scores_to_db()`](https://whtns.github.io/numbatHelpers/reference/save_cell_scores_to_db.md)).

- cells:

  Optional character vector of cell barcodes the caller needs. When
  supplied, `NULL` is returned unless the cache covers every one of them
  – a partial cache would leave holes in the annotation, and rows
  written from a different cell set carry a `hypoxia_score` rescaling
  that does not apply.

- sqlite_path:

  Path to the SQLite database.

## Value

A data.frame with row names = cell and columns `hypoxia`, `MT`,
`hypoxia_score` (ordered to match `cells` when given), or `NULL`.
