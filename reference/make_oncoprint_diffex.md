# Perform differential expression analysis

Perform differential expression analysis

## Usage

``` r
make_oncoprint_diffex(
  large_filter_expressions,
  cluster_dictionary,
  interesting_samples,
  cis_diffex_clones,
  trans_diffex_clones,
  all_diffex_clones,
  large_clone_comparisons,
  rb_scna_samples,
  by_cluster = FALSE,
  ...
)
```

## Arguments

- large_filter_expressions:

  Parameter for large filter expressions

- cluster_dictionary:

  Cluster information

- interesting_samples:

  Parameter for interesting samples

- cis_diffex_clones:

  Parameter for cis diffex clones

- trans_diffex_clones:

  Parameter for trans diffex clones

- all_diffex_clones:

  Parameter for all diffex clones

- large_clone_comparisons:

  Parameter for large clone comparisons

- rb_scna_samples:

  Parameter for rb scna samples

- by_cluster:

  Cluster information

- ...:

  Additional arguments passed to other functions

## Value

Differential expression results
