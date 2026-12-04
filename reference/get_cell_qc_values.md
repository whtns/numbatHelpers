# Retrieve per-cell QC values for one Seurat object

Retrieve per-cell QC values for one Seurat object

## Usage

``` r
get_cell_qc_values(filepath, sqlite_path = DEFAULT_DB)
```

## Arguments

- filepath:

  Path used as primary key in `seurat_objects`.

- sqlite_path:

  Path to the SQLite database.

## Value

A data frame with cell-level QC columns.
