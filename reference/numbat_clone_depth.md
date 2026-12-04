# Per-cell read counts keyed to numbat clone

Per-cell read counts keyed to numbat clone

## Usage

``` r
numbat_clone_depth(clone_post, depth)
```

## Arguments

- clone_post:

  numbat's `clone_post` table (`cell`, `clone_opt`).

- depth:

  Output of
  [`get_sample_cell_depth()`](https://whtns.github.io/numbatHelpers/reference/get_sample_cell_depth.md).

## Value

A data frame with `clone` (character) and `nCount_gene`, or `NULL` when
nothing joins.
