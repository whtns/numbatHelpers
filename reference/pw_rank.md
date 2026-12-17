# Gene ranking statistic of one unit

With a replicate-aware statistic (pseudobulk `stat` present): trans =
stat; cis = log2FC residual on detect ("lfc") or stat ("wilcox").
Per-cell tables: "lfc" = log2FC of kept genes (cis: its residual on
detect); "wilcox" = sign(log2FC) x -log10(p).

## Usage

``` r
pw_rank(d, location, method = c("lfc", "wilcox"))
```

## Arguments

- d:

  One unit's rows, standardized by pw_from_seurat() or pw_from_deseq()

- location:

  "cis" or "trans"

- method:

  "lfc" (default) or "wilcox"

## Value

Numeric vector, one per row of d
