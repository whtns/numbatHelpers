# Per-chromosome SCNA map with arms, coordinates, states and cell fractions

One facet per chromosome, real Mb axis, centromere dashed, segments
coloured by state and labelled `state LLR=.. cells=..%`. The five
canonical RB windows are shaded on chr1/2/6/13/16 and those chromosomes
are always shown, so an absent RB call reads as clearly as a present
one.

## Usage

``` r
plot_numbat_scna_map(nb, title = "", ncol = 4)
```

## Arguments

- nb:

  A numbat object.

- title:

  Panel title.

- ncol:

  Facet columns.

## Value

A ggplot, or NULL if the object has no usable segmentation.

## Examples

``` r
nb <- readRDS(numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds"))
plot_numbat_scna_map(nb, title = "SRX0000001")
```
