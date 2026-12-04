# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_enrichment_recurrence_by_cluster(
  enrichment_tables,
  num_recur = 2,
  mytitle = "",
  n_slice = 10,
  by_cluster = TRUE,
  pvalueCutoff = 0.3
)
```

## Arguments

- enrichment_tables:

  Parameter for enrichment tables

- num_recur:

  Parameter for num recur

- mytitle:

  Plot title

- n_slice:

  Parameter for n slice

- by_cluster:

  Cluster information

- pvalueCutoff:

  Threshold value for filtering

## Value

ggplot2 plot object
