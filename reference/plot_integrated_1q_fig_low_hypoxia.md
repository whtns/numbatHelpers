# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_integrated_1q_fig_low_hypoxia(
  seu_path = "output/seurat/integrated_1q/integrated_seu_1q_complete.rds",
  cluster_orders,
  plot_path = tempfile(tmpdir = "results", fileext = ".pdf")
)
```

## Arguments

- seu_path:

  Path to the integrated 1q Seurat `.rds`.

- cluster_orders:

  Cluster information

- plot_path:

  File path

## Value

ggplot2 plot object
