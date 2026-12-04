# Attach a depth bin column to a numbat annotation frame

numbat's `plot_phylo_heatmap()` melts every non-`cell` column of `annot`
into one value column with `value.factor = TRUE`, so a numeric depth
would be coerced to character and ordered lexicographically. The column
therefore has to be discrete before it goes in.

## Usage

``` r
add_depth_annot(annot, counts)
```

## Arguments

- annot:

  Data frame with a `cell` column (e.g. cell + clone_opt).

- counts:

  Named numeric vector of per-cell counts, names = cell barcodes.

## Value

`annot` with a `depth` column appended, or unchanged when no cell
matches.
