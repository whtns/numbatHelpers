# numbat::plot_bulks() with a read-count histogram beside each clone's row

Reproduces `numbat::plot_bulks(ncol = 1, title = TRUE)` row for row,
then, when `clone_depth` is given, puts that clone's per-cell
`nCount_gene` histogram at the right of its row. The x axis (log10) is
shared by every row, so clones can be compared by eye; the y axis is the
fraction of that clone's cells, so a 200-cell clone and a 4,000-cell
clone draw at the same height. Dashed red is the pipeline's
`nCount_gene > 1000` filter; solid blue the clone median; dotted grey
the whole-sample median.

## Usage

``` r
plot_bulks_with_depth(
  bulk,
  clone_depth = NULL,
  ...,
  threshold = 1000,
  title_size = 8,
  hist_width = 0.12
)
```

## Arguments

- bulk:

  A `bulk_clones` table; `sample` is the clone id.

- clone_depth:

  Output of
  [`numbat_clone_depth()`](https://whtns.github.io/numbatHelpers/reference/numbat_clone_depth.md),
  or `NULL` for plain numbat rows.

- ...:

  Passed to
  [`numbat::plot_psbulk()`](https://kharchenkolab.github.io/numbat/reference/plot_psbulk.html)
  (e.g. `min_LLR`, `allele_only`).

- threshold:

  Count filter to mark.

- title_size:

  Row title size, as in `plot_bulks()`.

- hist_width:

  Relative width of the histogram column.

## Value

A patchwork.
