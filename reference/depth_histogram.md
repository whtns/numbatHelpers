# One log-scaled per-cell QC histogram with its filter line and median

Shared by both halves of
[`plot_cell_depth_panel()`](https://whtns.github.io/numbatHelpers/reference/plot_cell_depth_panel.md)
so the reads and genes histograms are drawn identically.

## Usage

``` r
depth_histogram(v, threshold, title, x_lab)
```

## Arguments

- v:

  Numeric vector of per-cell values.

- threshold:

  Filter threshold to mark (dashed red).

- title, x_lab:

  Panel title and x-axis label.

## Value

A ggplot, or `NULL` when `v` has no positive values.
