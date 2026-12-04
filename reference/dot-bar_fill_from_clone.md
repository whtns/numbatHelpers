# Clone palette for a bar variable that relabels the clones

Returns a named colour vector (names = levels of `bar_var`) taken from
the `clone` factor's own
[`scales::hue_pal()`](https://scales.r-lib.org/reference/pal_hue.html)
colours – the palette
[`Seurat::DimPlot()`](https://satijalab.org/seurat/reference/DimPlot.html)
and the heatmap's clone annotation both use – so a bar panel grouped by
a relabelled clone column reads in the same colours as the rest of the
collage. Returns `NULL` unless `bar_var` and `clone` are in strict 1:1
correspondence, in which case there is no clone colour to inherit.

## Usage

``` r
.bar_fill_from_clone(meta, bar_var)
```

## Arguments

- meta:

  A Seurat `@meta.data` carrying `clone` and `bar_var` columns.

- bar_var:

  Name of the bar-grouping column.

## Value

Named character vector of colours, or `NULL`.
