# Split a hypoxia-scored Seurat object into low/high subsets by clustering

Sweeps `resolutions` coarse-to-fine, flagging clusters whose mean
`hypoxia_score` is a high-side outlier (see
[`identify_hypoxia_clusters()`](https://whtns.github.io/numbatHelpers/reference/identify_hypoxia_clusters.md)).
Every resolution is logged, but the drop is anchored at `r_flag` – the
LOWEST resolution at which anything flags. All cells of every cluster
flagged at `r_flag` go high. The survivors are then re-clustered at
`r_flag + recluster_step` and any cluster still flagging there is
dropped too; this confirmatory clean-up **iterates** at
`r_flag + k * recluster_step`, k = 1, 2, ..., until a pass flags
nothing, so residual hypoxia that only becomes separable at a much finer
scale is still caught. `hypoxia_round` records which pass took a cell (1
= primary drop at `r_flag`; 2, 3, ... = the confirmatory passes, so the
log shows which resolution finally separated each pocket).

## Usage

``` r
split_hypoxia_by_clusters(
  hypoxia_seu_path,
  resolutions = seq(0.2, 1.2, by = 0.2),
  stability_tol = 0.05,
  stability_window = 2,
  recluster_step = 0.4,
  confirmatory_drop = TRUE,
  max_confirmatory_rounds = 5,
  max_recluster_res = NULL,
  write_diagnostics = TRUE,
  n_iter = 1,
  hypoxia_genes = .hypoxia_marker_set,
  top_n = 20,
  top_markers_n = 5,
  mad_k = 3,
  min_hyp_markers = 2,
  max_dom_frac = 0.7,
  split_assay = "gene",
  low_assay = "gene",
  high_assay = "SCT",
  write_qc = TRUE
)
```

## Arguments

- hypoxia_seu_path:

  Path to a `*_seu_hypoxia.rds` (has `hypoxia_score`, a `pca` reduction,
  and ideally a `umap`).

- resolutions:

  Louvain resolutions to sweep, coarse to fine (default
  `seq(0.2, 1.2, by = 0.2)`). All are logged; the drop happens at the
  lowest *stable* one (`r_flag`, see `stability_tol`).

- stability_tol:

  Relative tolerance (default 0.05) used to pick `r_flag`: the anchor is
  the lowest resolution whose flagged-cell count is within this fraction
  of the next `stability_window` flagging resolutions'. This rejects a
  too-coarse resolution that *detects* the hypoxic population but
  under-resolves it – capturing only part of it and merging the rest
  into neighbouring clusters (SRX10264518: 507 cells at res 0.2 vs a
  stable ~660 from 0.4 up). If no resolution stabilises, falls back to
  the one flagging the most cells so the split never knowingly
  under-drops.

- stability_window:

  How many successive resolutions the anchor's count must agree with
  (default 2). One is not enough: a monotonically rising count can
  contain a spurious one-step flat spot (SRX22868102 goes 385, 480, 437,
  434, 538, 566 – 0.6 and 0.8 agree to 0.7% but the population is still
  growing), and anchoring there under-drops by ~20%. Requiring two
  successive agreements rejects that flat spot and advances to the real
  plateau.

- recluster_step:

  Resolution increment per confirmatory pass; pass `k` re-clusters the
  survivors at `r_flag + k * recluster_step` (default 0.4).

- confirmatory_drop:

  Whether clusters still flagging in a confirmatory pass are also
  assigned to the high subset (default `TRUE`, and the passes then
  iterate to convergence). Set `FALSE` to run a single pass that records
  the residual in the log without dropping it.

- max_confirmatory_rounds:

  Safety cap on the number of confirmatory drop passes (default 5).
  Hitting it warns – the low subset may still hold hypoxia.

- max_recluster_res:

  Ceiling for the confirmatory ladder: stop once
  `r_flag + k * recluster_step` would exceed it. Defaults to
  `max(resolutions)` so the confirmatory passes never explore beyond the
  swept range – above it, clusters fragment and the MAD fence gets
  easier to clear, so an unbounded ladder manufactures drops. Note this
  means a sample whose `r_flag` is already the top resolution gets the
  primary drop only.

- write_diagnostics:

  Whether to emit the three per-sample stage heatmap PDFs (at `r_flag`
  before the drop, at `r_flag` after it, and at
  `r_flag + recluster_step`).

- n_iter:

  Deprecated, retained for call-site back-compatibility; the split is
  now always a single pass plus the confirmatory clean-up.

- hypoxia_genes, top_n, top_markers_n, mad_k, min_hyp_markers,
  max_dom_frac:

  Passed to
  [`identify_hypoxia_clusters()`](https://whtns.github.io/numbatHelpers/reference/identify_hypoxia_clusters.md).
  `min_hyp_markers` defaults to 2 here (marker gate on) and
  `max_dom_frac` to 0.70 (direct phase gate on), unlike the diagnostic
  defaults of 0 / NULL. Together they flag a cluster only when it is a
  score outlier, carries \>= 2 hypoxia markers, AND is phase-mixed
  (dominant-phase fraction \< 0.70). Phase is computed once up front via
  [`annotate_cell_cycle_without_1q()`](https://whtns.github.io/numbatHelpers/reference/annotate_cell_cycle_without_1q.md)
  if not already present.

- split_assay:

  Assay used for the partition clustering (default "gene").

- low_assay, high_assay:

  Assays passed to
  [`subset_seu_by_expression()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_expression.md)
  for the low/high subset re-clustering (defaults match the prior
  pipeline: gene for low, SCT for high).

- write_qc:

  Whether to emit a per-sample QC PDF.

## Value

Named character vector `c(low = ..., high = ...)` of output RDS paths,
or `NA_character_` for a missing input.

## Details

After labelling, the established
[`subset_seu_by_expression()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_expression.md)
path produces the `*_hypoxia_low_seu.rds` / `*_hypoxia_high_seu.rds`
outputs (re-clustering over its own full resolution grid, markers, UMAP,
hash metadata, barcode DB) so every downstream target is unchanged. The
`r_flag + recluster_step` clustering is diagnostic only and is not what
the persisted low object carries.
