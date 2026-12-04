# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_putative_marker_across_samples(
  mymarkers,
  seu_paths,
  plot_type = FeaturePlot,
  group_by = "gene_snn_res.0.2",
  extension = "_filtered"
)
```

## Arguments

- mymarkers:

  Parameter for mymarkers

- seu_paths:

  File path

- plot_type:

  Parameter for plot type

- group_by:

  Character string (default: "gene_snn_res.0.2")

- extension:

  Character string (default: "\_filtered")

## Value

ggplot2 plot object
