# Read stored subclone labels

Read stored subclone labels

## Usage

``` r
read_clone_labels(sample_ids = NULL, sqlite_path = "batch_hashes.sqlite")
```

## Arguments

- sample_ids:

  optional sample ids to return

- sqlite_path:

  the hash database

## Value

tibble as written by
[`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md).
Stops if the database file or its `clone_labels` table does not exist.

## See also

Other clone labels and SCNA tables:
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md),
[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md),
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md),
[`simplify_gt()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt.md),
[`simplify_gt_col()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt_col.md),
[`subset_to_1q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_1q.md),
[`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md)

## Examples

``` r
nb_file <- numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds")
simp <- list(SRX0000001 = compute_clone_simplifications(nb_file))
labels <- build_clone_labels(nb_file, simp)
labels
#>    sample_id clone_opt
#> 1 SRX0000001         1
#> 2 SRX0000001         2
#> 3 SRX0000001         3
#>                                                                           GT_opt
#> 1                                                                               
#> 2     1a,2a,3a,4b,5b,6a,7b,8a,9a,10a,11a,12b,13a,14a,15a,17a,18a,19a,20a,21a,22a
#> 3 1a,2a,3a,4b,5b,6a,7b,8a,9a,10a,11a,12b,13a,14a,15a,16b,17a,18a,19a,20a,21a,22a
#>   n_cells
#> 1      16
#> 2      22
#> 3      22
#>                                                                                                   scna
#> 1                                                                                                     
#> 2      1q- 2q- 3q- 4q- 5q- 6q- 7p- 8q- 9q- 10q- 11q- 12q- 13q- 14q- 15q- 17q- 18q- 19p- 20q- 21q- 22q-
#> 3 1q- 2q- 3q- 4q- 5q- 6q- 7p- 8q- 9q- 10q- 11q- 12q- 13q- 14q- 15q- 16q- 17q- 18q- 19p- 20q- 21q- 22q-

db <- tempfile(fileext = ".sqlite")
write_clone_labels_db(labels, yaml_md5 = "example", sqlite_path = db)
read_clone_labels("SRX0000001", sqlite_path = db)
#> # A tibble: 3 × 7
#>   sample_id  clone_opt GT_opt                 n_cells scna  yaml_md5 recorded_at
#>   <chr>          <int> <chr>                    <int> <chr> <chr>    <chr>      
#> 1 SRX0000001         1 ""                          16 ""    example  2026-12-04…
#> 2 SRX0000001         2 "1a,2a,3a,4b,5b,6a,7b…      22 "1q-… example  2026-12-04…
#> 3 SRX0000001         3 "1a,2a,3a,4b,5b,6a,7b…      22 "1q-… example  2026-12-04…
```
