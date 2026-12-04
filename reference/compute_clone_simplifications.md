# Compute clone simplifications from a numbat RDS file

Derives a named list mapping SCNA labels (e.g. "1q+", "16q-") to primary
segment names by reading segs_consensus from the numbat object and
classifying each non-neutral segment by chromosomal arm (p = before
centromere, q = after) using hg38 centromere midpoints.

## Usage

``` r
compute_clone_simplifications(numbat_rds_path)
```

## Arguments

- numbat_rds_path:

  Path to a numbat RDS file

## Value

Named list of SCNA_label -\> segment_name, or an empty list if no
non-neutral segments are found

## Details

When multiple segments share the same SCNA label, the alphabetically
first segment name is chosen as the primary representative.

## See also

Other clone labels and SCNA tables:
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md),
[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md),
[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md),
[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
[`simplify_gt()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt.md),
[`simplify_gt_col()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt_col.md),
[`subset_to_1q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_1q.md),
[`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md)

## Examples

``` r
nb_file <- numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds")
simp <- compute_clone_simplifications(nb_file)
head(simp)
#> $`10q-`
#> [1] "10a"
#> 
#> $`11q-`
#> [1] "11a"
#> 
#> $`12q-`
#> [1] "12b"
#> 
#> $`13q-`
#> [1] "13a"
#> 
#> $`14q-`
#> [1] "14a"
#> 
#> $`15q-`
#> [1] "15a"
#> 
```
