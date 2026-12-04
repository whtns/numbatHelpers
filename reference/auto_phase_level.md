# Auto-generate a cell-cycle phase label per cluster

Data-driven replacement for the hand-maintained `phase` assignments in
`data/scna_cluster_order.csv` (which go stale when clustering changes).
For each cluster of `group.by`, assigns one phase label by this
precedence (high -\> low):

1.  **hsp** : \>= `marker_min` of top-`top_n` markers are heat-shock
    genes

2.  **pm** : \>= `marker_min` of top-`top_n` markers are post-mitotic
    genes (pm clusters can have high G2M.Score + very low S.Score, so
    they are called from markers, not score)

3.  **s_star** : cluster mean S.Score is a high-side outlier across
    clusters (robust z: median + `s_star_k` \* MAD of per-cluster means)

4.  **g1/s/g2m**: otherwise the modal Seurat `Phase` (majority of
    cells), lower-cased

## Usage

``` r
auto_phase_level(
  seu,
  group.by,
  top_n = 10,
  marker_min = 2,
  s_star_k = 3,
  seurat_assay = "SCT"
)
```

## Arguments

- seu:

  A Seurat object with `S.Score`, `G2M.Score`, `Phase` in `meta.data`
  and a `group.by` cluster column.

- group.by:

  Cluster metadata column name (e.g. "SCT_snn_res.0.6").

- top_n, marker_min:

  Marker-rule window and hit threshold.

- s_star_k:

  Robust-z multiplier for the s_star outlier fence.

- seurat_assay:

  Assay for marker ranking (default "SCT").

## Value

Named character vector mapping each `group.by` cluster value to its
phase label. Falls back to modal Phase (or "other") when markers/scores
are unavailable.
