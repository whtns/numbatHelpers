# Clear numbat's clonal-LOH flag so it cannot override a recolouring

`plot_psbulk()` guards on `'loh' %in% colnames(bulk)`, so setting the
column to `FALSE` is enough – the column is kept rather than dropped,
since other numbat code reads it.

## Usage

``` r
numbat_clear_clonal_loh(bulk, suppress = TRUE)
```

## Arguments

- bulk:

  A pseudobulk table.

- suppress:

  `FALSE` returns `bulk` untouched.

## Value

`bulk`, with `loh` set to `FALSE` if present.
