# Retrieve QC metric summaries for one or all objects

Retrieve QC metric summaries for one or all objects

## Usage

``` r
get_qc_metrics(filepath = NULL, metric = NULL, sqlite_path = DEFAULT_DB)
```

## Arguments

- filepath:

  Optional filepath filter.

- metric:

  Optional metric name filter (e.g. "nFeature_RNA").

- sqlite_path:

  Path to the SQLite database.

## Value

A data frame with quantile columns.
