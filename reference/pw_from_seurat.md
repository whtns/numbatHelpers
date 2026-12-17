# Standardize a per-cell (Seurat FindMarkers) diffex table for pathway ranking

Standardize a per-cell (Seurat FindMarkers) diffex table for pathway
ranking

## Usage

``` r
pw_from_seurat(de, min_pct = 0.1)
```

## Arguments

- de:

  Data frame with avg_log2FC, p_val, pct.1, pct.2

- min_pct:

  Genes detected in fewer than this share of both groups are not ranked
  (lfc ranking)

## Value

`de` plus log2FC, p, stat (NA: no replicate-aware statistic), detect
(log10 mean pct, the x of the dosage trend) and keep
