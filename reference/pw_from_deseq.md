# Standardize a pseudobulk DESeq2 results table for pathway ranking

Standardize a pseudobulk DESeq2 results table for pathway ranking

## Usage

``` r
pw_from_deseq(res)
```

## Arguments

- res:

  Data frame with log2FoldChange, pvalue, stat, baseMean

## Value

`res` plus log2FC, p, stat (Wald), detect (log10 baseMean + 1) and keep
(all TRUE)
