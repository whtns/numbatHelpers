# Dot plot of an enrichment result

Draws a clusterProfiler dot plot of a GSEA or ORA result. For GSEA with
`signed = TRUE`, activated and suppressed sets are drawn in separate
panels.

## Usage

``` r
plot_enrichment(
  gse,
  p_val_cutoff = NULL,
  signed = TRUE,
  analysis_method = c("gsea", "ora"),
  result_slot = "result",
  showCategory = 10
)
```

## Arguments

- gse:

  A clusterProfiler result (e.g. from
  [`enrichment_analysis()`](https://whtns.github.io/numbatHelpers/reference/enrichment_analysis.md)).

- p_val_cutoff:

  If set, show every set with adjusted p-value at or below this instead
  of the top `showCategory`.

- signed:

  For GSEA, split the plot into up- and down-regulated sets.

- analysis_method:

  `"gsea"` or `"ora"`.

- result_slot:

  Slot of `gse` holding the result table (`"result"`, or
  `"compareClusterResult"` for merged results).

- showCategory:

  Number of sets shown when `p_val_cutoff` is `NULL`.

## Value

A ggplot (an empty one if plotting fails).

## See also

Other enrichment:
[`enrichment_analysis()`](https://whtns.github.io/numbatHelpers/reference/enrichment_analysis.md)
