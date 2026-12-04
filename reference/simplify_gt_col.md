# Translate a numbat genotype string into SCNA labels

Maps the comma-separated segment ids of one `GT_opt` value to SCNA
labels using `scna_key`.

## Usage

``` r
simplify_gt_col(gt_val, scna_key)
```

## Arguments

- gt_val:

  One `GT_opt` value, e.g. `"1a,16b"`.

- scna_key:

  Data frame with columns `seg` and `scna`.

## Value

A single string of SCNA labels (`""` for diploid).

## See also

Other clone labels and SCNA tables:
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md),
[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md),
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md),
[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
[`simplify_gt()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt.md),
[`subset_to_1q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_1q.md),
[`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md)
