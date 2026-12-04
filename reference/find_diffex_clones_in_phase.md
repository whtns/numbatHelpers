# Perform differential expression analysis

Perform differential expression analysis

## Usage

``` r
find_diffex_clones_in_phase(
  seu_path,
  phase = "g1",
  scna_of_interest = "2p",
  numbat_rds_files,
  large_clone_comparisons,
  location = "cis"
)
```

## Arguments

- seu_path:

  File path

- phase:

  Character string (default: "g1")

- scna_of_interest:

  Character string (default: "2p")

- numbat_rds_files:

  File path

- large_clone_comparisons:

  Parameter for large clone comparisons

- location:

  Character string (default: "cis")

## Value

Differential expression results
