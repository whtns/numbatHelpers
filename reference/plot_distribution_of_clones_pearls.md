# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_distribution_of_clones_pearls(
  seu,
  seu_name,
  var_x = "scna",
  var_y = "SCT_snn_res.0.6",
  avg_line = NULL
)
```

## Arguments

- seu:

  Seurat object

- seu_name:

  Parameter for seu name

- var_x:

  Character string (default: "scna")

- var_y:

  Character string (default: "SCT_snn_res.0.6")

- avg_line:

  Parameter for avg line

## Value

ggplot2 plot object
