# Split cells by presence of one CNV segment

Split cells by presence of one CNV segment

## Usage

``` r
split_by_cnv(returned_meta, myseg = "2a")
```

## Arguments

- returned_meta:

  Parameter for returned meta

- myseg:

  Character string (default: "2a")

## Value

A list of two cell-barcode vectors: cells with the segment absent and
present (posterior \> 0.5).
