# speckle test of cluster proportions between clones

speckle test of cluster proportions between clones

## Usage

``` r
run_speckle(
  seu_path = "output/seurat/SRX11133594_filtered_seu.rds",
  group.by = "SCT_snn_res.0.6"
)
```

## Arguments

- seu_path:

  File path

- group.by:

  Character string (default: "SCT_snn_res.0.6")

## Value

ggplot2 plot object
