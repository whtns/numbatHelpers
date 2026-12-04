# Create a plot visualization

Create a plot visualization

## Usage

``` r
poster_plot_markers(
  seu,
  metavar = "batch",
  num_markers = 5,
  selected_values = NULL,
  return_plotly = FALSE,
  marker_method = "presto",
  seurat_assay = "gene",
  hide_technical = NULL,
  unique_markers = FALSE,
  p_val_cutoff = 1,
  ...
)
```

## Arguments

- seu:

  Seurat object

- metavar:

  Character string (default: "batch")

- num_markers:

  Parameter for num markers

- selected_values:

  Parameter for selected values

- return_plotly:

  Logical flag (default: FALSE)

- marker_method:

  Character string (default: "presto")

- seurat_assay:

  Character string (default: "gene")

- hide_technical:

  Parameter for hide technical

- unique_markers:

  Logical flag (default: FALSE)

- p_val_cutoff:

  Threshold value for filtering

- ...:

  Additional arguments passed to other functions

## Value

ggplot2 plot object
