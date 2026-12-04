# Bin per-cell counts into fixed, cross-sample-comparable depth classes

Bin per-cell counts into fixed, cross-sample-comparable depth classes

## Usage

``` r
depth_bins(n)
```

## Arguments

- n:

  Numeric vector of per-cell counts (`nCount_gene`).

## Value

An ordered factor with levels `<=1k`, `1-2.5k`, `2.5-5k`, `5-10k`,
`>10k`.
