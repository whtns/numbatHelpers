# Sweep QC threshold combinations and plot cell survival landscape

Calls apply_filter_criteria over a grid of mito/nCount/nFeature
thresholds and returns a faceted ggplot. No Seurat I/O — operates
entirely on the tibble from extract_filter_metadata.

## Usage

``` r
plot_filter_sweep(filter_meta, param_grid = NULL)
```

## Arguments

- filter_meta:

  Tibble from extract_filter_metadata (can be combined across samples
  with dplyr::bind_rows).

- param_grid:

  Optional data frame with columns mito, nCount, nFeature. Defaults to
  expand.grid of c(5,10,15,20) x c(500,1000,2000) x c(500,1000,2000).

## Value

A ggplot2 object.
