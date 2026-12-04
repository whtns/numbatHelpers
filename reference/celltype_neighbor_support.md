# Dominant excluded group among each cell's nearest neighbors

Dominant excluded group among each cell's nearest neighbors

## Usage

``` r
celltype_neighbor_support(emb, seed_group, k = 20L)
```

## Arguments

- emb:

  Numeric matrix, cells x dimensions (rownames = cells).

- seed_group:

  Character vector over the rows of `emb`: the group of each excluded
  (seed) cell, NA for cells that are not excluded.

- k:

  Neighbors per cell (self excluded); capped at `nrow(emb) - 1`.

## Value

data.frame with `group` (most frequent seed group among the neighbors;
NA when no neighbor is a seed) and `share` (its share of the k
neighbors), rownames = cells.
