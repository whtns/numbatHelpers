# Panel genes that count only together with another gene

panel -\> c(gene = required_gene): the gene's expression is set to 0 in
cells where the required gene is not detected before the panel score is
taken. GLUL is broadly expressed by tumor cells, so it supports a Muller
call only alongside RLBP1 (#58).

## Usage

``` r
celltype_panel_conditional()
```

## Value

Named list of named character vectors.
