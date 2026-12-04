# Plot hypoxia score for a Seurat object

Create a simple scatter-style plot of the per-cell hypoxia score stored
in the Seurat object's metadata. This function expects a column named
`hypoxia_score` in `seu@meta.data`.

## Usage

``` r
plot_hypoxia_score(seu_path, threshold = 0.5)
```

## Arguments

- seu_path:

  Path to a Seurat `.rds` with `hypoxia_score` in its metadata; `NA`
  returns `NA`.

- threshold:

  Score threshold drawn as a dashed line.

## Value

A ggplot2 object showing per-cell hypoxia scores.
