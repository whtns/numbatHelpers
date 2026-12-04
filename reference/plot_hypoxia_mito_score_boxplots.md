# Boxplot of per-cluster hypoxia and mitochondrial score by resolution

Same layout as the composite-score boxplot — one facet per sample,
clustering resolution on x, one point per cluster coloured by its split
decision — but with two dodged boxes per resolution: the raw
HALLMARK_HYPOXIA module score and the raw mitochondrial module score.
Sharing one y axis is the point: it shows which of the two halves pushed
a flagged cluster over the fence.

## Usage

``` r
plot_hypoxia_mito_score_boxplots(
  split_log_csv,
  hypoxia_seu_paths = NULL,
  out_pdf = "results/hypoxia_cluster_split/hypoxia_mito_score_boxplots.pdf",
  resolutions = seq(0.2, 1.2, by = 0.2),
  split_assay = "gene",
  tol = 1e-06
)
```

## Arguments

- split_log_csv:

  Path to the collated split log (`hypoxia_split_log_collated`).

- hypoxia_seu_paths:

  `hypoxia_seus` — only read if the log lacks the two columns. `NULL`
  disables the replay path.

- out_pdf:

  Output PDF path.

- resolutions, split_assay:

  Passed to
  [`replay_cluster_score_means()`](https://whtns.github.io/numbatHelpers/reference/replay_cluster_score_means.md).

- tol:

  Absolute tolerance when reconciling replayed `mean_score` against the
  log.

## Value

`out_pdf` on success, `NA_character_` if there was nothing to plot.

## Details

Reads `mean_hypoxia` / `mean_mito` straight from the split log when
present, otherwise recovers them with
[`replay_cluster_score_means()`](https://whtns.github.io/numbatHelpers/reference/replay_cluster_score_means.md)
and keeps only the clusters that reconcile with the log on both
`n_cells` and `mean_score`, so a cluster mapping that drifted cannot be
plotted as if it were the split's.
