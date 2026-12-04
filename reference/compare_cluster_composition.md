# Compare cluster composition across SCNA types or processing stages

Compare cluster composition across SCNA types or processing stages

## Usage

``` r
compare_cluster_composition(
  sqlite_path = DEFAULT_DB,
  group_by = c("scna_type", "processing_stage")
)
```

## Arguments

- sqlite_path:

  Path to the SQLite database.

- group_by:

  Column from `seurat_objects` to group by (`"scna_type"` or
  `"processing_stage"`).

## Value

A data frame with one row per (group, cluster).
