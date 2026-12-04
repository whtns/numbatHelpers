# Differential expression between two clones of an integrated object

Differential expression between two clones of an integrated object

## Usage

``` r
make_clone_comparison_integrated(
  mysegs,
  comparison,
  seu,
  mynbs,
  location = "cis"
)
```

## Arguments

- mysegs:

  Parameter for mysegs

- comparison:

  Parameter for comparison

- seu:

  Seurat object

- mynbs:

  Parameter for mynbs

- location:

  Character string (default: "cis")

## Value

A differential-expression table for the clone pair.
