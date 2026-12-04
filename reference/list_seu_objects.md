# List all tracked Seurat objects

List all tracked Seurat objects

## Usage

``` r
list_seu_objects(sqlite_path = DEFAULT_DB, stage = NULL, scna = NULL)
```

## Arguments

- sqlite_path:

  Path to the SQLite database.

- stage:

  Optional processing stage filter (e.g. "debranched").

- scna:

  Optional SCNA type filter (e.g. "1q").

## Value

A data frame with one row per tracked object.
