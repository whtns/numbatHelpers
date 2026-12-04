# Per-clone carried segments, as genomic intervals

Per-clone carried segments, as genomic intervals

## Usage

``` r
numbat_clone_intervals(segs, clone_post)
```

## Arguments

- segs:

  A `segs_consensus` table for the round `clone_post` came from.

- clone_post:

  A `clone_post` table carrying `clone_opt` and `GT_opt`.

## Value

data.frame of clone / CHROM / gs / ge / cons_state, or NULL.
