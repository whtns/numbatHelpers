# Read retained cell barcodes for a Seurat object from the database

Read retained cell barcodes for a Seurat object from the database

## Usage

``` r
read_cell_barcodes_from_db(filepath, sqlite_path = "batch_hashes.sqlite")
```

## Arguments

- filepath:

  Path to the Seurat RDS file

- sqlite_path:

  Path to the SQLite database

## Value

Character vector of cell barcodes, or NULL if not found
