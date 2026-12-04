# Identify outlier-hypoxia clusters at one grouping

A cluster is flagged hypoxia if its mean `hypoxia_score` is a high-side
outlier among the per-cluster means, using a robust z rule:
`mean_score > median(means) + mad_k * mad(means)` (MAD scaled to be
SD-consistent). This is robust to several elevated clusters because the
median and MAD are dominated by the bulk majority – unlike a Tukey
fence, whose Q3 is inflated by the very clusters it should catch.
Flagging is independent of hypoxia marker-gene presence; the marker
columns (`top_markers`, `n_hyp_markers`, `matched_genes`) are reported
for interpretation only.

## Usage

``` r
identify_hypoxia_clusters(
  seu,
  grp,
  hypoxia_genes = .hypoxia_marker_set,
  top_n = 20,
  top_markers_n = 5,
  mad_k = 3,
  min_hyp_markers = 0,
  max_dom_frac = NULL,
  return_detail = FALSE
)
```

## Arguments

- seu:

  Seurat object with the grouping column `grp` and a `hypoxia_score`
  metadata column.

- grp:

  Name of the cluster grouping column in `seu@meta.data`.

- hypoxia_genes:

  Character vector of marker genes (default `.hypoxia_marker_set()`);
  used only to populate the informational `n_hyp_markers` /
  `matched_genes` columns.

- top_n:

  Window of top markers (by logFC, padj \< 0.5) scanned for the
  hypoxia-gene overlap columns.

- top_markers_n:

  Number of top markers per cluster reported in the `top_markers` column
  (default 5).

- mad_k:

  Robust-z multiplier for the outlier threshold (default 3).

- min_hyp_markers:

  Minimum number of hypoxia marker genes a cluster must carry in its
  top-`top_n` markers to be flagged, in addition to being a score
  outlier (default 0 = score-only, marker-independent). Set \> 0 to
  suppress pure cell-cycle-phase clusters that score high on the
  snoRNA-host-gene-laden hypoxia module without genuine hypoxia markers.

- max_dom_frac:

  Direct phase-purity gate. When non-NULL and the object carries a
  `Phase` metadata column, a cluster is flagged only if it is
  phase-MIXED – i.e. its dominant cell-cycle-phase fraction is
  `< max_dom_frac` (default `NULL` = no phase gate). Set e.g. 0.70 so
  phase-restricted clusters (a single dominant G1/S/G2M phase) are NOT
  swept into the high-hypoxia subset even when they carry hypoxia
  markers (the snoRNA-host ride-along). Clusters with no usable Phase
  info (`dom_frac` NA) are treated permissively (the gate does not block
  them; the marker gate still governs).

- return_detail:

  If `TRUE`, return the full per-cluster decision table (one row per
  cluster) instead of just the flagged cluster ids.

## Value

By default a character vector of outlier cluster ids (possibly empty).
With `return_detail = TRUE`, a data.frame with columns `cluster`,
`n_cells`, `top_markers`, `n_hyp_markers`, `matched_genes`,
`mean_score`, `mean_hypoxia`, `mean_mito`, `dom_frac`, `outlier_fence`,
`is_outlier`, `phase_mixed`, `flagged`. Never errors – returns an empty
result of the requested shape on failure.

`mean_score` is the flagging statistic: the per-cluster mean of the
COMPOSITE `hypoxia_score`, which
[`add_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/add_hypoxia_score.md)
builds as `rescale(rowMeans(hypoxia, MT))` with `MT` stored negated.
That composite cannot be decomposed after the fact, so `mean_hypoxia`
(raw HALLMARK_HYPOXIA module score) and `mean_mito` (raw MT module
score, un-negated so higher = more mitochondrial) are recorded alongside
it. They do not affect any decision – they are logged so a reader can
tell whether a flagged cluster is high on hypoxia genes or merely low on
mitochondrial content.
