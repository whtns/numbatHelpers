# Retrieve cluster composition for one Seurat object

Retrieve cluster composition for one Seurat object

## Usage

``` r
get_cluster_composition(filepath, sqlite_path = DEFAULT_DB)
```

## Arguments

- filepath:

  Path used as primary key in `seurat_objects`.

- sqlite_path:

  Path to the SQLite database.

## Value

A data frame with cluster, n_cells, pct_cells columns.
