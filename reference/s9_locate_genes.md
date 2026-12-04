# Locate genes relative to an S9 pair's differing segments

Port of locate_genes() in src/fig_s9_clone_diffex.R.

## Usage

``` r
s9_locate_genes(symbols, segs, acquired)
```

## Arguments

- symbols:

  Gene symbols

- segs:

  Output of s9_differing_segments()

- acquired:

  Acquired RB SCNAs, e.g. c("1q+", "16q-")

## Value

tibble symbol, chr, start, end, location (cis / edge_other / trans /
unmapped; unmapped = no grch38 coordinates, so neither cis nor trans)
