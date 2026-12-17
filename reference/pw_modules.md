# Gene-set modules: sets overlapping at Jaccard \>= `jaccard` (average linkage)

Gene-set modules: sets overlapping at Jaccard \>= `jaccard` (average
linkage)

## Usage

``` r
pw_modules(pathways, sets, jaccard = 0.35)
```

## Arguments

- pathways:

  Set names

- sets:

  Gene sets (pw_gene_sets())

- jaccard:

  Overlap threshold

## Value

Tibble pathway, module, rp_share (share of ribosomal-protein genes),
module_size
