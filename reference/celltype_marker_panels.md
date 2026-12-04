# Marker panels used to confirm an excluded call

Panels from src/audit_composite_diploid.R (rod, rbc, microglia, bipolar)
and src/audit_diploid_identity_v2.R (vascular, stromal, rpe), plus an
immune panel that covers lymphoid cells. The old `glia` panel (RLBP1,
GLUL, SLC1A3, GFAP, CLU) was split on 2026-11-23 (#58): GLUL and CLU are
expressed by tumor cells, so it was not specific. `muller` counts GLUL
only in cells that also express RLBP1 (see
[`celltype_panel_conditional()`](https://whtns.github.io/numbatHelpers/reference/celltype_panel_conditional.md)).
Inner-retinal panels added 2026-12-02 for `other_retinal`: horizontal,
amacrine, rgc.

## Usage

``` r
celltype_marker_panels()
```

## Value

Named list of gene vectors.
