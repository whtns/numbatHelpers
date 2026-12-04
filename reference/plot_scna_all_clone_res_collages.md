# All-clone SCNA collages across a resolution sweep, hypoxia-removed cells marked

Builds one marker-heatmap + phase + UMAP + tree + clustree collage per
requested resolution on the FULL (all-clone) filtered object, and
colours each clustree node by the fraction of its cells that were
removed during hypoxia splitting. A companion UMAP panel shows the
removed cells directly.

## Usage

``` r
plot_scna_all_clone_res_collages(
  seu_path,
  scna_of_interest,
  resolutions = seq(0.2, 1.4, by = 0.2),
  high_hypoxia_paths = NULL,
  nb_paths = NULL,
  clone_simplifications = NULL,
  assay = "SCT",
  bar_signif = TRUE,
  bar_signif_min_cells = 20,
  score_annotations = NULL
)
```

## Arguments

- seu_path:

  Path to a filtered Seurat `.rds` (all clones).

- scna_of_interest:

  SCNA token used only in the output basename label.

- resolutions:

  Resolution vector (default `seq(0.2, 1.4, by = 0.2)`).

- high_hypoxia_paths:

  Character vector of `*_hypoxia_high_seu.rds` paths (e.g. the
  `seus_high_hypoxia` target). The one whose SRX id matches this sample
  supplies the removed-cell barcodes; if none matches, nothing is marked
  removed and the collage is still produced.

- nb_paths, clone_simplifications:

  Passed through to
  [`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md)
  for the clone/segment tree panels.

- assay:

  Assay whose `<assay>_snn_res.<r>` columns are swept (default "SCT").

- bar_signif, bar_signif_min_cells:

  Passed through to
  [`plot_seu_marker_heatmap()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap.md).

- score_annotations:

  Continuous per-cell metadata columns to draw as heatmap column
  annotations beside the cell-cycle scores, e.g.
  `c("hypoxia_score", "mito_score")`. Missing columns are computed via
  [`.ensure_hypoxia_scores()`](https://whtns.github.io/numbatHelpers/reference/dot-ensure_hypoxia_scores.md).
  `NULL` (default) keeps the cell-cycle-only annotation.

## Value

Character vector of written PDF paths, one per resolution (`NA` for a
skipped resolution). Never errors – best-effort, like the two-clone
sibling.
