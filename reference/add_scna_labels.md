# Join stored subclone labels onto a Seurat object's cells

Matches on GT_opt within the sample, so the join does not depend on
clone numbering. Sets `seu$scna` to a factor ordered by clone number.
Cells without a clone_opt (not in numbat's clone_post) get NA.

## Usage

``` r
add_scna_labels(
  seu,
  sample_id,
  diploid_label = "",
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- seu:

  Seurat object with GT_opt in its metadata

- sample_id:

  the object's sample; a vector of the same length as the cells for
  merged objects

- diploid_label:

  label for the diploid clone (stored as "")

- sqlite_path:

  the hash database

## Value

`seu` with `scna` replaced

## See also

Other clone labels and SCNA tables:
[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md),
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md),
[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
[`simplify_gt()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt.md),
[`simplify_gt_col()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt_col.md),
[`subset_to_1q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_1q.md),
[`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md)
