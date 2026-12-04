# Build the subclone label table from numbat outputs and the clone simplifications

Build the subclone label table from numbat outputs and the clone
simplifications

## Usage

``` r
build_clone_labels(numbat_rds_files, large_clone_simplifications)
```

## Arguments

- numbat_rds_files:

  paths to `<sample>_numbat.rds`; clone_post is read from each

- large_clone_simplifications:

  parsed large_clone_simplifications.yaml

## Value

tibble with sample_id, clone_opt, GT_opt, n_cells, scna

## See also

[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md)
for a worked example.

Other clone labels and SCNA tables:
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md),
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md),
[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
[`simplify_gt()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt.md),
[`simplify_gt_col()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt_col.md),
[`subset_to_1q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_1q.md),
[`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md)
