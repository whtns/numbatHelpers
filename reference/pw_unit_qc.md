# Per-unit clone differences in depth, percent.mt and G2M score

Per-unit clone differences in depth, percent.mt and G2M score

## Usage

``` r
pw_unit_qc(qc)
```

## Arguments

- qc:

  Per key x clusters x group ("with"/"without") medians: cells,
  nCount_RNA, percent.mt, G2M.Score

## Value

Tibble key, clusters, depth_log2, d_percent_mt, d_g2m
