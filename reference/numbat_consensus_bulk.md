# Colour a pseudobulk table by the consensus segment states

Every clone is coloured identically, by the consensus call. Makes the
panel agree with the heatmap, at the cost of asserting each call on
every clone – including the root/normal clone. Use
[`numbat_clone_geno_bulk()`](https://whtns.github.io/numbatHelpers/reference/numbat_clone_geno_bulk.md)
for per-clone carriage.

## Usage

``` r
numbat_consensus_bulk(bulk, segs, suppress_clonal_loh = TRUE)
```

## Arguments

- bulk:

  A `bulk_clones` table carrying `seg_cons`.

- segs:

  The `segs_consensus` table for the round `bulk` was retested against:
  `bulk_clones_<k>` goes with `segs_consensus_<k>`.

- suppress_clonal_loh:

  As in
  [`numbat_clone_geno_bulk()`](https://whtns.github.io/numbatHelpers/reference/numbat_clone_geno_bulk.md).

## Value

`bulk`, recoloured.
