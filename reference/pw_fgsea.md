# fgsea on one ranking

fgsea on one ranking

## Usage

``` r
pw_fgsea(stats, sets, min_size, max_size = 500, nproc = 1)
```

## Arguments

- stats:

  Named numeric ranking (non-finite and duplicated names dropped)

- sets:

  Gene sets (restricted to the ranked genes)

- min_size, max_size:

  Set size limits after restriction

- nproc:

  fgsea workers

## Value

Tibble pathway, size, NES, pval, padj, leading_edge (first 15); NULL if
\< 30 genes or no set
