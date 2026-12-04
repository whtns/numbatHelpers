# Retrieve top marker genes for one Seurat object

Retrieve top marker genes for one Seurat object

## Usage

``` r
get_cluster_markers(filepath, top_n = 5, sqlite_path = DEFAULT_DB)
```

## Arguments

- filepath:

  Path used as primary key in `seurat_objects`.

- top_n:

  Number of top markers to return per cluster.

- sqlite_path:

  Path to the SQLite database.

## Value

A data frame with cluster, marker_rank, and gene_name columns.
