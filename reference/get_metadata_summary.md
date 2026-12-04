# Summarise metadata columns for one Seurat object

Summarise metadata columns for one Seurat object

## Usage

``` r
get_metadata_summary(filepath, sqlite_path = DEFAULT_DB)
```

## Arguments

- filepath:

  Path used as primary key in `seurat_objects`.

- sqlite_path:

  Path to the SQLite database.

## Value

A data frame with one row per metadata column.
