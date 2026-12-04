# Relabel numbat mutation-graph edges with SCNA names

Replaces the segment ids on the edges of `mynb$mut_graph` with the
chromosome names in `rb_scnas`.

## Usage

``` r
simplify_gt(
  mynb,
  rb_scnas = c(`1` = "1q", `2` = "2p", `6` = "6p", `8` = "8p", `11` = "11p", `13` =
    "13q", `16` = "16q")
)
```

## Arguments

- mynb:

  A numbat result object.

- rb_scnas:

  Named vector: chromosome name to SCNA label.

## Value

The modified numbat object.

## See also

Other clone labels and SCNA tables:
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md),
[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md),
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md),
[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
[`simplify_gt_col()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt_col.md),
[`subset_to_1q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_1q.md),
[`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md)
