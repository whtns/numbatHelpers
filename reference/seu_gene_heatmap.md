# Marker-gene heatmap of a Seurat object

Marker-gene heatmap of a Seurat object

## Usage

``` r
seu_gene_heatmap(
  seu,
  marker_col = "clusters",
  group.by = "ident",
  cells = NULL,
  layer = "scale.data",
  assay = NULL,
  group.bar.height = 0.01,
  column_split = NULL,
  row_split = NULL,
  col_arrangement = "ward.D2",
  mm_col_dend = 30,
  embedding = "pca",
  factor_cols = NULL,
  summarize = FALSE,
  hide_legends = NULL,
  heatmap_features = NULL,
  seurat_assay = "SCT",
  features = NULL,
  cluster_rows = FALSE,
  ...
)
```

## Arguments

- seu:

  Seurat object

- marker_col:

  Color specification

- group.by:

  Character string (default: "ident")

- cells:

  Cell identifiers or information

- layer:

  Character string (default: "scale.data")

- assay:

  Parameter for assay

- group.bar.height:

  Parameter for group.bar.height

- column_split:

  Color specification

- row_split:

  Parameter for row split

- col_arrangement:

  Color specification

- mm_col_dend:

  Color specification

- embedding:

  Character string (default: "pca")

- factor_cols:

  Color specification

- summarize:

  Logical flag (default: FALSE)

- hide_legends:

  Parameter for hide legends

- heatmap_features:

  Parameter for heatmap features

- seurat_assay:

  Character string (default: "SCT")

- features:

  Parameter for features

- cluster_rows:

  Cluster information

- ...:

  Additional arguments passed to other functions

## Value

ggplot2 plot object
