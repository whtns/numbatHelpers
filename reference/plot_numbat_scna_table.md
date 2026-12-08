# Render the SCNA table as a page-sized graphic

Render the SCNA table as a page-sized graphic

## Usage

``` r
plot_numbat_scna_table(scna_tbl, title = "")
```

## Arguments

- scna_tbl:

  Output of
  [`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md).

- title:

  Title above the table.

## Value

A gtable, or NULL when there is nothing to show.

## Examples

``` r
nb <- readRDS(numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds"))
scna <- numbat_scna_table(nb)
tbl <- plot_numbat_scna_table(head(scna, 8), title = "SRX0000001")
grid::grid.newpage()
grid::grid.draw(tbl)
```
