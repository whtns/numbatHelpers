# Perform enrichment analysis

Perform enrichment analysis

## Usage

``` r
compare_corresponding_enrichments(
  enrichment_list,
  common_seus = NULL,
  plot_path = tempfile(tmpdir = "results", fileext = ".pdf"),
  ...
)
```

## Arguments

- enrichment_list:

  Parameter for enrichment list

- common_seus:

  Parameter for common seus

- plot_path:

  File path

- ...:

  Additional arguments passed to other functions

## Value

ggplot2 plot object
