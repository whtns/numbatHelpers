# Assess hypoxia threshold x clustering resolution for one sample.

Assess hypoxia threshold x clustering resolution for one sample.

## Usage

``` r
assess_hypoxia_clustering_grid(
  hypoxia_seu_path,
  thresholds = c(0.5, 0.4, 0.3),
  resolutions = c(0.2, 0.4),
  assay = "gene",
  plot_path = NULL,
  csv_path = NULL
)
```

## Arguments

- hypoxia_seu_path:

  Path to a \*\_seu_hypoxia.rds file (must contain a hypoxia_score
  column, and ideally a precomputed SNN graph + UMAP).

- thresholds:

  Numeric hypoxia thresholds; low = score \<= t, high = \> t.

- resolutions:

  Numeric Louvain resolutions to cluster each subset at.

- assay:

  Assay whose SNN graph is used for clustering (default "gene").

- plot_path:

  Output PDF path (auto-derived from sample id if NULL).

- csv_path:

  Output CSV summary path (auto-derived if NULL).

## Value

list(plot = , summary = ), or NULL on bad input.
