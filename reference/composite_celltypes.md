# Cell-type labels accepted into the composite diploid

Lower-case plae labels, both spellings (plot_celltype_predictions()
assigns the singular; objects carrying an older whole-object `type`
column have the plural).

## Usage

``` r
composite_celltypes(include_pr_precursor = TRUE)
```

## Arguments

- include_pr_precursor:

  Include photoreceptor precursors (default TRUE, issue \#54).

## Value

Character vector of lower-case labels.
