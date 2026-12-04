# Cell-cycle scoring without 1q genes

Cell-cycle scoring without 1q genes

## Usage

``` r
annotate_cell_cycle_without_1q(seu, organism = "human", ...)
```

## Arguments

- seu:

  Seurat object

- organism:

  Character string (default: "human")

- ...:

  Additional arguments passed to other functions

## Value

The Seurat object with S and G2M scores computed from cell-cycle genes
outside 1q.
