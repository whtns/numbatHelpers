# Subset a Seurat object to 1q clones

Select cells from the Seurat object that belong to predefined 1q clone
batches. This function expects `seu@meta.data` to contain `batch` and
`clone_opt` fields.

## Usage

``` r
select_1q_clones(seu, slug = "", ...)
```

## Arguments

- seu:

  A Seurat object.

- slug:

  Optional slug string.

- ...:

  Additional arguments forwarded to
  [`assign_phase_clusters()`](https://whtns.github.io/numbatHelpers/reference/assign_phase_clusters.md).

## Value

A Seurat object filtered to the selected 1q clone cells.
