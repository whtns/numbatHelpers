# Calculate scores for the given data

Calculate scores for the given data

## Usage

``` r
score_and_heatmap_seu(
  seu_path,
  gene_lists,
  group.by = "SCT_snn_res.0.4",
  leiden_cluster_file = NULL
)
```

## Arguments

- seu_path:

  File path

- gene_lists:

  Gene names or identifiers

- group.by:

  Character string (default: "SCT_snn_res.0.4")

- leiden_cluster_file:

  File path

## Value

ggplot2 plot object
