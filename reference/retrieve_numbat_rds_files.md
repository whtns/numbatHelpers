# Find numbat result files

Lists every `<accession>_numbat.rds` under `numbat_dir` (recursively),
named by accession.

## Usage

``` r
retrieve_numbat_rds_files(
  numbat_dir = "output/numbat_sridhar",
  kept_samples = NULL
)
```

## Arguments

- numbat_dir:

  Directory holding numbat output.

- kept_samples:

  Accessions to keep; `NULL` keeps all.

## Value

A named character vector of paths (empty, with a warning, if none are
found).

## See also

Other numbat I/O:
[`make_all_numbat_plots()`](https://whtns.github.io/numbatHelpers/reference/make_all_numbat_plots.md),
[`numbatHelpers_example()`](https://whtns.github.io/numbatHelpers/reference/numbatHelpers_example.md)

## Examples

``` r
retrieve_numbat_rds_files(numbatHelpers_example())
#> /home/runner/work/_temp/Library/numbatHelpers/extdata/numbat/SRX0000001/SRX0000001_numbat.rds
retrieve_numbat_rds_files(numbatHelpers_example(), kept_samples = "SRX0000001")
#> /home/runner/work/_temp/Library/numbatHelpers/extdata/numbat/SRX0000001/SRX0000001_numbat.rds
```
