# The bulk_clones table whose clone membership is round k's

`bulk_clones_<k>` holds round k's segments but round k-1's membership,
so the table describing round k's clones is `bulk_clones_<k+1>` – or
`bulk_clones_final`, which is the only table whose membership and
segments are both the last round's.

## Usage

``` r
numbat_membership_bulk(sample_dir, k)
```

## Arguments

- sample_dir:

  The sample's numbat output directory.

- k:

  The round whose clones are wanted.

## Value

A data.frame, or `NULL` if no such table exists.
