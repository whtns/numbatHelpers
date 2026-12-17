# GSEA for every unit of a standardized diffex table

GSEA for every unit of a standardized diffex table

## Usage

``` r
pw_gsea_units(
  d,
  sets,
  unit_cols,
  min_size = c(cis = 5, trans = 10),
  method = "lfc",
  max_size = 500,
  nproc = 1
)
```

## Arguments

- d:

  Standardized table (pw_from_seurat() / pw_from_deseq()) with a
  `location` column

- sets:

  Gene sets

- unit_cols:

  Columns that identify a unit besides `location` (every distinct
  combination is one unit)

- min_size:

  Named minimum set size per location, e.g. c(cis = 5, trans = 10)

- method:

  Ranking, see pw_rank()

- max_size, nproc:

  See pw_fgsea()

## Value

fgsea rows with the unit columns and location
