# Calibrated marker-panel support

For each panel: score = mean log1p(CP10k) over its genes; cells are
binned by log10 depth (quantiles of the calibration cells); a cell is
positive when its score exceeds the calibration cells' q-quantile in its
depth bin and is \> 0.

## Usage

``` r
celltype_marker_support(
  seu,
  calib,
  q = 0.99,
  n_bins = 5L,
  assay = "gene",
  lognorm = NULL
)
```

## Arguments

- seu:

  Seurat object.

- calib:

  Logical vector over cells: the calibration population (confident tumor
  cells).

- q:

  Quantile (default 0.99).

- n_bins:

  Depth bins (default 5).

- assay:

  Assay whose counts are used.

- lognorm:

  Optional precomputed log-normalised matrix and UMI totals (list with
  `m` and `umi`); computed from `assay` if `NULL`.

## Value

data.frame with `celltype_pos_<panel>` columns, rownames = cells. All
FALSE when there are fewer than 20 calibration cells.
