# Stouffer combination of unit z over clusters, per phase type and pooled

Unit z = sign(NES) x qnorm(p / 2). Combined over the rows of each group
of `by` x `level`, and over `by` alone (level = `pooled`).

## Usage

``` r
pw_stouffer(g, by, level = "phase_level", pooled = "any")
```

## Arguments

- g:

  GSEA rows with NES, pval and the `by` and `level` columns

- by:

  Grouping columns, e.g. c("location", "acquired", "tumor", "pathway")

- level:

  Phase-type column

- pooled:

  Label of the pooled level

## Value

Tibble of `by`, `level`, z
