# Which consensus round on disk a numbat object's segmentation came from

Compares the object's `segs_consensus` against every
`segs_consensus_k.tsv` in the sample's numbat directory. Matching on the
sorted segment breakpoints rather than on the whole table is deliberate:
the object's copy has been through `relevel_chrom()` and column classes
may differ, but breakpoints are what define a round's segmentation.

## Usage

``` r
numbat_match_round(segs, sample_dir, max_round = 12L)
```

## Arguments

- segs:

  The object's `segs_consensus`.

- sample_dir:

  Directory holding the sample's per-round numbat output.

- max_round:

  Highest round index to look for.

## Value

Integer round index, or `NA_integer_` if nothing on disk matches.
