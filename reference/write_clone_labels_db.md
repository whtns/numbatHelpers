# Replace the stored labels for the samples in `labels`

Only the clone_labels_sqlite target should call this (one writer; see
the one-tar_make rule in CLAUDE.md).

## Usage

``` r
write_clone_labels_db(labels, yaml_md5, sqlite_path = "batch_hashes.sqlite")
```

## Arguments

- labels:

  output of
  [`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md)

- yaml_md5:

  md5 of the clone simplifications YAML the labels came from

- sqlite_path:

  the hash database

## Value

hash of `labels`, invisibly; a target returns it so dependents rerun
only when the labels change

## See also

Other clone labels and SCNA tables:
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md),
[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md),
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md),
[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
[`simplify_gt()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt.md),
[`simplify_gt_col()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt_col.md),
[`subset_to_1q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_1q.md)
