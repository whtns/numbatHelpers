# Subset a Seurat object to 16q clones

Select cells from the Seurat object that belong to predefined 16q clone
batches. This function expects `seu@meta.data` to contain `batch` and
`clone_opt` fields.

## Usage

``` r
select_16q_clones(seu, file_id = NULL, slug = "", ...)
```

## Arguments

- seu:

  A Seurat object.

- file_id:

  Optional file/sample identifier.

- slug:

  Optional slug string.

- ...:

  Additional arguments forwarded to
  [`assign_phase_clusters()`](https://whtns.github.io/numbatHelpers/reference/assign_phase_clusters.md).

## Value

A Seurat object filtered to the selected 16q clone cells.
