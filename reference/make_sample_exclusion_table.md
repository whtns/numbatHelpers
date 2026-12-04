# Build per-sample exclusion and SCNA-suitability table

One row per sample with exclusion_reason and suitable_Xq columns.
exclusion_reason priority: normal_control \> bad_qc \> no_diploid_clone
\> no_scna_status \> retained. suitable_Xq is TRUE if the sample appears
in `rb_scna_samples[["Xq"]]`, regardless of exclusion_reason (so a
bad_qc sample that was still included in an SCNA analysis will show
suitable = TRUE).

## Usage

``` r
make_sample_exclusion_table(
  study_cell_stats,
  excluded_samples,
  normal_ctrl_samples,
  rb_scna_samples,
  path = "results/table_sample_exclusion.csv"
)
```

## Arguments

- study_cell_stats:

  Data frame from collect_study_metadata() (per-cell rows)

- excluded_samples:

  Character vector from the excluded_samples pipeline target

- normal_ctrl_samples:

  Accessions of the normal-control samples.

- rb_scna_samples:

  Named list from the rb_scna_samples pipeline target

- path:

  Output CSV path

## Value

path (invisibly)
