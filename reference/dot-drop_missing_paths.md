# Flatten a list of file paths, dropping skips and missing files

Flatten a list of file paths, dropping skips and missing files

## Usage

``` r
.drop_missing_paths(x)
```

## Arguments

- x:

  A path, or list/vector of paths, possibly containing `NA` (a skipped
  sample) or paths that were never written.

## Value

A plain character vector of paths that exist on disk (possibly empty).
