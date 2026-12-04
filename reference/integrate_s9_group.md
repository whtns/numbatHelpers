# Integrate the S9 clone pairs of one group

Each tumor contributes only the cells of its pair's two clones (s9_group
= with / without). Same engine as integration_by_scna_clones():
seuratTools::integration_workflow(), then ScaleData, dimension reduction
and clustering at 0.2-2.0 on the integrated assay. The gene assay is
joined and cell cycle rescored (as annotate_integrated_states()), and
`clusters` / `phase_level` come from assign_auto_phase_clusters() at
`resolution`.

## Usage

``` r
integrate_s9_group(
  group_tbl,
  resolution = "integrated_snn_res.0.4",
  min_cells = 20,
  out_dir = "output/seurat/integrated_s9"
)
```

## Arguments

- group_tbl:

  Rows of make_s9_integration_groups() for one group

- resolution:

  Integrated cluster column to phase-label

- min_cells:

  Minimum cells per sample to include it.

- out_dir:

  Output directory

## Value

Path to \<group_id\>\_filtered_seu.rds
