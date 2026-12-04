# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_fig_08d(
  plot_path = "results/fig_08d.pdf",
  integrated_seu_path = "output/seurat/integrated_16q/integrated_seu_16q_complete.rds",
  direction = "down",
  p_val_adj_threshold = 0.1,
  recurrence_threshold = 2,
  n_genes = 10,
  ident.1 = "16q-",
  ident.2 = ".diploid",
  ...
)
```

## Arguments

- plot_path:

  File path

- integrated_seu_path:

  File path

- direction:

  Character string (default: "down")

- p_val_adj_threshold:

  Threshold value for filtering

- recurrence_threshold:

  Threshold value for filtering

- n_genes:

  Gene names or identifiers

- ident.1:

  Cell identities or groups

- ident.2:

  Cell identities or groups

- ...:

  Additional arguments passed to other functions

## Value

ggplot2 plot object
