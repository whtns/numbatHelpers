# Cell-type groups excluded at the filtering stage (decided 2026-11-13, \#54)

Every non-photoreceptor-lineage group with a marker panel. Exclusion
also needs panel support (see
[`celltype_marker_support()`](https://whtns.github.io/numbatHelpers/reference/celltype_marker_support.md)).
`other_retinal` (horizontal, amacrine, AC/HC precursor and ganglion
cells) was added 2026-12-02 with its own panels; progenitors (`rpc`,
`neurogenic`) are never excluded.

## Usage

``` r
celltype_m2_excluded_groups()
```

## Value

Character vector of groups.
