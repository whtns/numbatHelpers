# Integration overview figure (Fig. 4, Fig. 5, Fig. S21)

Clone distribution figure of the integrated object, then the cell-cycle
clone plots of the integrated object and of each sample side by side.

## Usage

``` r
plot_paper_integration_fig(
  annotated_paths,
  scna,
  labeled_values = "g2_m",
  plot_path = paste0("results/fig_", scna, "_integrated.pdf")
)
```

## Arguments

- annotated_paths:

  Output of annotate_integrated_states()

- scna:

  "1q", "2p", "6p" or "16q"

- labeled_values:

  Phase levels to label in the clone cc plots

- plot_path:

  Output pdf

## Value

list(plot, table)
