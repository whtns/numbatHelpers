# ComplexHeatmap of a Seurat object

ComplexHeatmap of a Seurat object

## Usage

``` r
seu_complex_heatmap(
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
  column_split_label_rot = NULL,
  column_split_label_gp = grid::gpar(fontsize = 9),
  numeric_col_hues = NULL,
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

- column_split_label_rot:

  Angle (degrees) at which to draw the `column_split` level names above
  the heatmap, e.g. `45`. ComplexHeatmap's own column titles only rotate
  to 0/90, and at 0 the titles of narrow blocks collide – the collage
  heatmaps routinely split into 8+ clusters across the panel, which
  renders as one unreadable run of overlapping text. Setting this
  suppresses the built-in titles and draws them as a rotated
  `anno_block` above the group bar instead. `NULL` (default) keeps
  ComplexHeatmap's titles.

- column_split_label_gp:

  [`grid::gpar()`](https://rdrr.io/r/grid/gpar.html) for those labels.

- numeric_col_hues:

  Named character vector of colours, one per NUMERIC `group.by` column,
  e.g. `c(hypoxia_score = "#762A83")`. Each named column's annotation is
  drawn as a `white -> colour` ramp instead of taking whatever
  [`scales::hue_pal()`](https://scales.r-lib.org/reference/pal_hue.html)
  hands it. Without this the numeric annotations are coloured by
  position, so adding one continuous annotation silently recolours every
  other one; pinning the columns that matter keeps a score the same
  colour across collages. Unnamed / absent columns fall back to the
  positional palette.

- ...:

  Additional arguments passed to other functions

## Value

A ComplexHeatmap object.
