# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_recurrence(
  diffex_input,
  scna_of_interest,
  segment_region = "cis",
  oncoprint_settings,
  clone_trees,
  n_genes = 20
)
```

## Arguments

- diffex_input:

  Parameter for diffex input

- scna_of_interest:

  Parameter for scna of interest

- segment_region:

  Character string (default: "cis")

- oncoprint_settings:

  Parameter for oncoprint settings

- clone_trees:

  Parameter for clone trees

- n_genes:

  Gene names or identifiers

## Value

ggplot2 plot object
