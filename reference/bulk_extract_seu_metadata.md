# Bulk-extract metadata from a named character vector of filepaths

Designed for use as a `tar_target()` command when `filepaths` is a
targets upstream dependency. Calls
[`extract_seu_metadata()`](https://whtns.github.io/numbatHelpers/reference/extract_seu_metadata.md)
on each path and returns the filepaths invisibly (so the target stores a
small value).

## Usage

``` r
bulk_extract_seu_metadata(filepaths, sqlite_path = DEFAULT_DB, ...)
```

## Arguments

- filepaths:

  Named character vector of Seurat RDS paths.

- sqlite_path:

  Path to the SQLite database.

- ...:

  Additional arguments forwarded to
  [`extract_seu_metadata()`](https://whtns.github.io/numbatHelpers/reference/extract_seu_metadata.md).

## Value

Invisibly returns `filepaths`.
