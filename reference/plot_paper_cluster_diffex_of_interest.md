# Diffex and enrichment between chosen cell-state clusters (Fig. S20)

Diffex and enrichment between chosen cell-state clusters (Fig. S20)

## Usage

``` r
plot_paper_cluster_diffex_of_interest(
  seu_path,
  comparisons,
  plot_path = "results/fig_1q_cluster_diffex_of_interest.pdf",
  xlsx_path = "results/fig_1q_cluster_diffex_of_interest.xlsx"
)
```

## Arguments

- seu_path:

  Annotated integrated object

- comparisons:

  Data frame with columns ident.1, ident.2 (`clusters` levels)

- plot_path, xlsx_path:

  Outputs

## Value

list(diffex, enrichment)
