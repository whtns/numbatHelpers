# Integrated clusters at alternative resolutions (Fig. S10-S12)

A clustree of integrated_snn_res.\*, then per resolution UMAPs by
cluster, next to the reviewed cell states (`clusters`), batch and SCNA
status.

## Usage

``` r
plot_integrated_resolutions(
  seu_path,
  scna,
  resolutions = seq(0.2, 1, by = 0.2),
  plot_path = paste0("results/fig_", scna, "_alt_resolutions.pdf")
)
```

## Arguments

- seu_path:

  Annotated integrated object

- scna:

  Label for titles

- resolutions:

  Resolutions to show

- plot_path:

  Output pdf

## Value

plot_path
