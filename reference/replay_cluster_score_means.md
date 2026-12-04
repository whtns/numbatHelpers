# Replay the hypoxia split's round-1 sweep to recover per-cluster score means

Reproduces the clustering that
[`split_hypoxia_by_clusters()`](https://whtns.github.io/numbatHelpers/reference/split_hypoxia_by_clusters.md)
performs in its round-1 resolution sweep and returns the per-cluster
mean of the raw hypoxia and mitochondrial module scores — the two
ingredients of `hypoxia_score` that the older split logs do not record.

## Usage

``` r
replay_cluster_score_means(
  hypoxia_seu_paths,
  resolutions = seq(0.2, 1.2, by = 0.2),
  split_assay = "gene"
)
```

## Arguments

- hypoxia_seu_paths:

  Character vector of `*_seu_hypoxia.rds` paths (the `hypoxia_seus`
  target). `NA`/missing entries are skipped.

- resolutions:

  Resolutions swept, matching the pipeline's call to
  [`split_hypoxia_by_clusters()`](https://whtns.github.io/numbatHelpers/reference/split_hypoxia_by_clusters.md)
  (default `seq(0.2, 1.2, by = 0.2)`).

- split_assay:

  Assay the split clusters on (default `"gene"`).

## Value

data.frame with `sample_id`, `resolution`, `cluster`, `n_cells`,
`mean_hypoxia`, `mean_mito`, `mean_score`. Zero rows if nothing could be
replayed. Never errors on a single bad sample — it is skipped with a
message.

## Details

The clustering is reproduced, not re-derived: same assay, same
`FindNeighbors(dims = 1:30, k.param = min(20, n - 1))` on the stored
`pca`, same `FindClusters` per resolution. Seurat's Louvain is seeded,
so given the same object this returns the same cluster assignments. Only
the expensive `presto::wilcoxauc()` marker scan is skipped — it feeds
the marker gate, not the score means. Verify rather than trust: the
caller reconciles `n_cells` and `mean_score` against the log (see
[`plot_hypoxia_mito_score_boxplots()`](https://whtns.github.io/numbatHelpers/reference/plot_hypoxia_mito_score_boxplots.md)).
