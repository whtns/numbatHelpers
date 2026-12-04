# Cohort summary of what each filter removes, by numbat genotype (issue \#54)

Reads the per-cell tibbles from
[`extract_filter_metadata()`](https://whtns.github.io/numbatHelpers/reference/extract_filter_metadata.md)
(the `filter_inspection_metadata` target) and plots, per sample, how
many cells each filter removes from aneuploid, diploid and un-genotyped
cells, with a page on the per-cell cell-type exclusion (M2 call +
marker-panel, cluster-majority or cluster-marker support).

## Usage

``` r
plot_filtering_impact(
  filter_meta,
  out_pdf = "results/filtering_impact.pdf",
  out_csv = "results/filtering_impact.csv"
)
```

## Arguments

- filter_meta:

  List (or data.frame) of per-sample tibbles from
  [`extract_filter_metadata()`](https://whtns.github.io/numbatHelpers/reference/extract_filter_metadata.md).

- out_pdf:

  Output PDF.

- out_csv:

  Output CSV: sample_id, role, fate, n, pct_of_role.

## Value

Character vector c(out_pdf, out_csv).
