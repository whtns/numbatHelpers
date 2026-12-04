# Cluster markers for one sample

Cluster markers for one sample

## Usage

``` r
collect_markers(
  numbat_rds_file,
  metavar = "gene_snn_res.0.2",
  num_markers = 5,
  selected_values = NULL,
  return_plotly = TRUE,
  marker_method = "presto",
  seurat_assay = "gene",
  hide_technical = "all",
  unique_markers = FALSE,
  p_val_cutoff = 1,
  ...
)
```

## Arguments

- numbat_rds_file:

  File path

- metavar:

  Character string (default: "gene_snn_res.0.2")

- num_markers:

  Parameter for num markers

- selected_values:

  Parameter for selected values

- return_plotly:

  Logical flag (default: TRUE)

- marker_method:

  Character string (default: "presto")

- seurat_assay:

  Character string (default: "gene")

- hide_technical:

  Character string (default: "all")

- unique_markers:

  Logical flag (default: FALSE)

- p_val_cutoff:

  Threshold value for filtering

- ...:

  Additional arguments passed to other functions

## Value

A marker table (or plotly table if `return_plotly = TRUE`).
