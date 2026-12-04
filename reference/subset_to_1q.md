# Keep the 1q comparison clones of the cohort

Keeps the hard-coded 1q comparison clones of each batch and labels cells
`w_scna`/`wo_scna`, then assigns phase clusters.

## Usage

``` r
subset_to_1q(seu, file_id = NULL, slug = "", ...)
```

## Arguments

- seu:

  A Seurat object.

- file_id:

  File name of the Seurat object, used as the key in the cluster-orders
  table.

- slug:

  Short tag added to output file names.

- ...:

  Passed to
  [`assign_phase_clusters()`](https://whtns.github.io/numbatHelpers/reference/assign_phase_clusters.md).

## Value

The subset Seurat object.

## See also

Other clone labels and SCNA tables:
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md),
[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md),
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md),
[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
[`simplify_gt()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt.md),
[`simplify_gt_col()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt_col.md),
[`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md)
