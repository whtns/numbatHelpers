# Differential expression between two clones

Differential expression between two clones

## Usage

``` r
make_clone_comparison(mysegs, comparison, seu, mynb, location = "cis")
```

## Arguments

- mysegs:

  Parameter for mysegs

- comparison:

  Parameter for comparison

- seu:

  Seurat object

- mynb:

  Numbat object

- location:

  Character string (default: "cis")

## Value

A differential-expression table for the clone pair, restricted to genes
in cis, trans or all.
