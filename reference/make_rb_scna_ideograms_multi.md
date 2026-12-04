# Karyograms of numbat SCNAs for several object versions

Karyograms of numbat SCNAs for several object versions

## Usage

``` r
make_rb_scna_ideograms_multi(
  nb_path,
  suffixes = c(unfiltered = "", filtered = "_subset", low_hypoxia = "_low_hypoxia"),
  midline_threshold = 0.4,
  filter_midline = FALSE
)
```

## Arguments

- nb_path:

  Numbat RDS file path

- suffixes:

  Named character vector mapping result names to filename suffixes

- midline_threshold:

  Threshold for midline filtering

- filter_midline:

  Whether to apply midline segment filtering

## Value

ggplot2 plot object

Named list: one list(plot=path, table=seg_table) per suffix
