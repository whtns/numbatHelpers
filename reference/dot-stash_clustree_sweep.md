# Stash the persisted resolution sweep under `clustree_res.*`

Copies every `<assay>_snn_res.<r>` column to `clustree_res.<r>`. The
collage builders overwrite `SCT_snn_res.0.6` with whichever resolution
they are plotting, so a clustree built from the `<assay>_snn_res.*`
columns after that point mislabels its 0.6 level. Call this BEFORE the
overwrite and
[`.build_clustree_panel()`](https://whtns.github.io/numbatHelpers/reference/dot-build_clustree_panel.md)
will read the untouched copies instead.

## Usage

``` r
.stash_clustree_sweep(seu, assay = "SCT")
```

## Arguments

- seu:

  A Seurat object.

- assay:

  Assay whose `<assay>_snn_res.*` columns hold the sweep.

## Value

`seu`, with the `clustree_res.*` columns added.
