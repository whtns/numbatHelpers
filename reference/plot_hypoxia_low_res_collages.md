# Two-resolution marker-heatmap collages for a low-hypoxia object

Emits the `*_heatmap_phase_scatter_patchwork.pdf` collage for a
`*_hypoxia_low_seu.rds` at two clustering resolutions: the hypoxia
split's anchor resolution (`r_flag`, the one whose clusters were
dropped) and `r_flag + step`. If the sample flagged nothing, defaults to
`fallback` (0.6 and 1.0), so every sample yields a comparable pair.

## Usage

``` r
plot_hypoxia_low_res_collages(
  low_seu_path,
  nb_paths = NULL,
  clone_simplifications = NULL,
  split_log_dir = "results/hypoxia_cluster_split",
  step = 0.4,
  fallback = c(0.6, 1),
  resolutions = NULL,
  assay = "SCT",
  recompute_pca = FALSE
)
```

## Arguments

- low_seu_path:

  Path to a `*_hypoxia_low_seu.rds`.

- nb_paths:

  Numbat RDS paths (for the clone tree panel); pass `NULL` to omit the
  clone tree.

- clone_simplifications:

  Passed through to
  [`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md).

- split_log_dir:

  Directory holding `<SRX>_hypoxia_split_log.csv`.

- step:

  Resolution increment above the anchor (default 0.4).

- fallback:

  Resolutions used when the sample flagged nothing (default
  `c(0.6, 1.0)`).

- resolutions:

  Optional explicit resolution vector. When supplied, the anchor logic
  is bypassed entirely and a collage is emitted at each of these
  resolutions (clustering on demand when the `<assay>_snn_res.<r>`
  column is absent). Use e.g. `seq(0.2, 1.2, 0.2)` for a full sweep.
  Default `NULL` keeps the anchor + `step` (or `fallback`) behaviour.

- assay:

  Assay whose `<assay>_snn_res.<r>` columns are used (default "SCT").

- recompute_pca:

  When `TRUE`, recompute a fresh PCA on the (already hypoxia-subsetted)
  low object and re-cluster EVERY requested resolution on it, instead of
  using the persisted `<assay>_snn_res.<r>` columns. Those persisted
  columns were clustered in the PCA inherited from the full pre-split
  object (PCA is not recomputed by
  [`subset_seu_by_expression()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_expression.md)),
  so the surviving cells are clustered on axes partly defined by the
  removed high-hypoxia cells; a fresh PCA re-orients the axes to the
  retained population and yields cleaner clusters at higher resolution.
  Falls back to the persisted-column path if the PCA recompute fails.
  Default `FALSE`.

## Value

Character vector of the PDF paths written (`NA_character_` per failed
resolution). Never errors — collages are best-effort.

## Details

The anchor is read from the split log's `anchor_resolution` column
(written by
[`split_hypoxia_by_clusters()`](https://whtns.github.io/numbatHelpers/reference/split_hypoxia_by_clusters.md))
rather than re-derived, so this cannot drift out of sync with the
split's own stability rule.

Output paths follow
[`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md)'s
naming with the resolution in the label segment, e.g.
`results/SRX11133592_hypoxia_low_seu.rds__filtered_res0.2_heatmap_phase_scatter_patchwork.pdf`.
