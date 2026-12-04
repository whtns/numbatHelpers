# Create a plot visualization

Create a plot visualization

## Usage

``` r
dotplot_recurrent_genes(
  diffex_list,
  x_var = "sample_id",
  recurrence_threshold = 3,
  n_genes = 50,
  p_val_adj_threshold = 0.05
)
```

## Arguments

- diffex_list:

  Parameter for diffex list

- x_var:

  Character string (default: "sample_id")

- recurrence_threshold:

  Threshold value for filtering

- n_genes:

  Gene names or identifiers

- p_val_adj_threshold:

  Threshold value for filtering

## Value

ggplot2 plot object
