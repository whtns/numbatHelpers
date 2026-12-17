# Residual of y from its loess trend on x (deviation from the dosage trend)

Residual of y from its loess trend on x (deviation from the dosage
trend)

## Usage

``` r
pw_dosage_residual(y, x)
```

## Arguments

- y, x:

  Numeric vectors (e.g. log2FC and detection)

## Value

Residuals; NA where y or x is not finite. Median-centred if 5-49 genes,
all NA below 5
