# Read all hypoxia Seurat RDS files and pull hypoxia_score metadata

Read all hypoxia Seurat RDS files and pull hypoxia_score metadata

## Usage

``` r
read_all_hypoxia_scores(files)
```

## Arguments

- files:

  Seurat `.rds` paths; the sample id is the file-name prefix before the
  first `_`.

## Value

A tibble with columns: sample_id, file, cell, hypoxia_score
