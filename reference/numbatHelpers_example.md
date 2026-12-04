# Paths to the bundled example numbat output

The package ships a small numbat result for one made-up sample,
`SRX0000001`. It holds 60 cells and 27 segments from numbat's TNBC1
example data, with three clones: diploid, and two aneuploid clones that
differ at segment `16b`. It is a plain list with `segs_consensus`,
`joint_post` and `clone_post`, which is enough for the table and label
functions. Plotting functions that call numbat's own methods need a real
numbat run. `data-raw/make_example.R` in the source package shows how
the file was made.

## Usage

``` r
numbatHelpers_example(file = NULL)
```

## Arguments

- file:

  Name of a file inside the example directory. If `NULL` (the default),
  the directory itself is returned, laid out like a numbat output
  directory (`<dir>/SRX0000001/SRX0000001_numbat.rds`).

## Value

A path.

## See also

Other numbat I/O:
[`make_all_numbat_plots()`](https://whtns.github.io/numbatHelpers/reference/make_all_numbat_plots.md),
[`retrieve_numbat_rds_files()`](https://whtns.github.io/numbatHelpers/reference/retrieve_numbat_rds_files.md)

## Examples

``` r
numbat_dir <- numbatHelpers_example()
retrieve_numbat_rds_files(numbat_dir)
#> /home/runner/work/_temp/Library/numbatHelpers/extdata/numbat/SRX0000001/SRX0000001_numbat.rds

nb <- readRDS(numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds"))
names(nb)
#> [1] "segs_consensus" "joint_post"     "clone_post"    
table(nb$clone_post$clone_opt)
#> 
#>  1  2  3 
#> 16 22 22 
```
