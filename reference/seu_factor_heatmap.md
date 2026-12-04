# Heatmap of factor (k-means/NMF) scores per cell

Heatmap of factor (k-means/NMF) scores per cell

## Usage

``` r
seu_factor_heatmap(
  seu,
  features = NULL,
  group.by = "ident",
  cells = NULL,
  layer = "scale.data",
  assay = NULL,
  group.bar.height = 0.01,
  column_split = NULL,
  col_arrangement = "ward.D2",
  mm_col_dend = 30,
  embedding = "pca",
  factor_cols = NULL,
  ...
)
```

## Arguments

- seu:

  Seurat object

- features:

  Parameter for features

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

- col_arrangement:

  Color specification

- mm_col_dend:

  Color specification

- embedding:

  Character string (default: "pca")

- factor_cols:

  Color specification

- ...:

  Additional arguments passed to other functions

## Value

A ComplexHeatmap object.
