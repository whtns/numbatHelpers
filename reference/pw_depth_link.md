# Depth link of each pathway: Spearman of unit NES with the clones' depth ratio

Depth link of each pathway: Spearman of unit NES with the clones' depth
ratio

## Usage

``` r
pw_depth_link(g, qc, min_units = 20)
```

## Arguments

- g:

  GSEA rows (key, clusters, location, pathway, NES)

- qc:

  pw_unit_qc() output

- min_units:

  Pathways with fewer QC-matched units are skipped

## Value

Tibble location, pathway, rho_depth, rho_mt, n_units_qc
