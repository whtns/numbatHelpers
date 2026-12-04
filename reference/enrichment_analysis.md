# Gene-set enrichment of a differential-expression table

Runs GSEA or ORA (clusterProfiler) on a differential-expression table.

## Usage

``` r
enrichment_analysis(
  df,
  fold_change_col = "avg_log2FC",
  analysis_method = c("gsea", "ora"),
  gene_set = "H",
  pvalueCutoff = 0.5,
  TERM2GENE = msig_h,
  annotate = TRUE
)
```

## Arguments

- df:

  Differential-expression table with gene symbols as row names.

- fold_change_col:

  Column holding the log fold change.

- analysis_method:

  Either `"gsea"` or `"ora"`.

- gene_set:

  MSigDB collection, e.g. `"H"` or `"C6"`.

- pvalueCutoff:

  Adjusted p-value cutoff.

- TERM2GENE:

  Term-to-gene table used when `gene_set` is not `"C6"`.

- annotate:

  If `TRUE`, add Entrez ids from `annotables::grch38`.

## Value

A clusterProfiler result object.

## See also

Other enrichment:
[`plot_enrichment()`](https://whtns.github.io/numbatHelpers/reference/plot_enrichment.md)
