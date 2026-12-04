# Per-cell QC values for one Seurat object

Per-cell QC values for one Seurat object

## Usage

``` r
retrieve_cell_stats(seu_path, sqlite_path = "batch_hashes.sqlite")
```

## Arguments

- seu_path:

  File path

- sqlite_path:

  Path to Seurat metadata SQLite database

## Value

A data frame of `cell`, `nCount_gene`, `nFeature_gene`, `percent.mt`
(from the database cache when present).
