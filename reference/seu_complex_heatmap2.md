# ComplexHeatmap of a Seurat object (variant)

ComplexHeatmap of a Seurat object (variant)

## Usage

``` r
seu_complex_heatmap2(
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
  hide_legends = NULL,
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

- hide_legends:

  Parameter for hide legends

- ...:

  Additional arguments passed to other functions

## Value

A ComplexHeatmap object.
