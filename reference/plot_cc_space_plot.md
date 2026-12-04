# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_cc_space_plot(
  seu_path = "output/seurat/SRX11133594_filtered_seu.rds",
  facet = FALSE,
  group_by = "clusters",
  color_by = "clusters"
)
```

## Arguments

- seu_path:

  File path

- facet:

  Logical flag (default: FALSE)

- group_by:

  Character string (default: "clusters")

- color_by:

  Color specification

## Value

ggplot2 plot object
