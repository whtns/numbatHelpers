# Fraction of each canonical RB arm covered by a supporting call

Fraction of each canonical RB arm covered by a supporting call

## Usage

``` r
numbat_rb_arm_frac(segs)
```

## Arguments

- segs:

  A `segs_consensus` table.

## Value

Named numeric, one entry per canonical event, each the union extent of
the segments supporting it divided by the length of the target arm.
