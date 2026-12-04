# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_effect_of_regression(
  filtered_seu_path,
  regressed_seu_path,
  resolution = 0.4,
  filter_dropped_cluster = NULL,
  regress_dropped_cluster = NULL,
  n_features = 2,
  ...
)
```

## Arguments

- filtered_seu_path:

  File path

- regressed_seu_path:

  File path

- resolution:

  Parameter for resolution

- filter_dropped_cluster:

  Cluster information

- regress_dropped_cluster:

  Cluster information

- n_features:

  Parameter for n features

- ...:

  Additional arguments passed to other functions

## Value

ggplot2 plot object
