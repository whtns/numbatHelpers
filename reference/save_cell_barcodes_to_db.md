# Save retained cell barcodes for a Seurat object to the database

Save retained cell barcodes for a Seurat object to the database

## Usage

``` r
save_cell_barcodes_to_db(
  filepath,
  sample_id,
  seu_type,
  cells,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- filepath:

  Path to the saved Seurat RDS file (used as primary key)

- sample_id:

  Sample identifier

- seu_type:

  Label for the seu subset type (e.g. "filtered", "hypoxia_low")

- cells:

  Character vector of retained cell barcodes

- sqlite_path:

  Path to the SQLite database

## Value

Invisibly returns filepath
