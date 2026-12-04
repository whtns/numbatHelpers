# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_celltype_predictions(
  seu_path,
  sample_id,
  plae_ref = NULL,
  group.by = "SCT_snn_res.0.4",
  query_genes = NULL
)
```

## Arguments

- seu_path:

  File path

- sample_id:

  Parameter for sample id

- plae_ref:

  Parameter for plae ref

- group.by:

  Character string (default: "SCT_snn_res.0.4")

- query_genes:

  Gene names or identifiers

## Value

ggplot2 plot object
