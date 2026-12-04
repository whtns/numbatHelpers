# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_diffex_genes_on_split_integrated_seu(
  plot_path = "results/fig_07d.pdf",
  integrated_seu_path = "output/seurat/integrated_1q/integrated_seu_1q_complete.rds",
  direction = "up",
  p_val_adj_threshold = 0.05,
  recurrence_threshold = 3,
  n_genes = 10,
  ident.1 = "w_scna",
  ident.2 = "wo_scna",
  ...
)
```

## Arguments

- plot_path:

  File path

- integrated_seu_path:

  File path

- direction:

  Character string (default: "up")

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
