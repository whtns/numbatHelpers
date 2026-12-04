# Upsert resolution dictionary into SQLite

Upsert resolution dictionary into SQLite

## Usage

``` r
upsert_resolution_dictionary(
  resolution_df,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- resolution_df:

  Data frame with columns file_id and resolution.

- sqlite_path:

  Path to the SQLite database file.

## Value

Invisibly returns the number of rows written.
