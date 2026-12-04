# Per-sample filtering steps: cells remaining after each filter, by numbat genotype (#54)

Replaces the unlabelled
[`plot_filtering_timeline()`](https://whtns.github.io/numbatHelpers/reference/plot_filtering_timeline.md)
bars. Steps follow the precedence in
[`annotate_filter_reason()`](https://whtns.github.io/numbatHelpers/reference/annotate_filter_reason.md)
(each cell is counted under the first filter that removes it): no numbat
genotype, QC, manual list, cell type (M2 call + marker, cluster-majority
or cluster-marker support). One panel per genotype (aneuploid / diploid
/ no genotype), each with its own y axis; the label above each bar gives
the cells that step removed.

## Usage

``` r
plot_filtering_steps(
  filter_meta,
  out_dir = "results/filtering_steps",
  out_pdf = "results/filtering_timelines.pdf"
)
```

## Arguments

- filter_meta:

  List or data.frame of per-cell metadata with `sample_id`,
  `filter_reason` and `GT_opt` (e.g. the `filter_inspection_metadata`
  target).

- out_dir:

  Directory for per-sample PDFs (`<sample>_filtering_steps.pdf`).

- out_pdf:

  Combined PDF (one page per sample).

## Value

Character vector: the combined PDF followed by the per-sample PDFs.
