# Assign auto-generated phase_level and phase-named clusters to a Seurat object

Shared helper for the plot builders: sets `seu@meta.data$phase_level`
from
[`auto_phase_level()`](https://whtns.github.io/numbatHelpers/reference/auto_phase_level.md)
at `group.by`, then builds the phase-prefixed `clusters` factor (e.g.
g1_0, g2_m_5, s_star_13, hsp_4) ordered by cell-cycle phase then cluster
number. Replaces the stale-prone join against
data/scna_cluster_order.csv.

## Usage

``` r
assign_auto_phase_clusters(
  seu,
  group.by,
  phase_order = c("pm", "g1", "g1_s", "s", "s_star", "s_g2", "g2", "g2_m", "hsp",
    "hypoxia", "other"),
  ...
)
```

## Arguments

- seu:

  A Seurat object with cell-cycle scores/Phase and a `group.by` column.

- group.by:

  Cluster metadata column (e.g. "SCT_snn_res.0.6").

- phase_order:

  Ordering of phase labels for arranging clusters.

- ...:

  Passed to
  [`auto_phase_level()`](https://whtns.github.io/numbatHelpers/reference/auto_phase_level.md).

## Value

`seu` with `phase_level` and factor `clusters` set in meta.data.
