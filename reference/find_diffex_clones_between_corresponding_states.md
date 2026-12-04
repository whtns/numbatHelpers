# Perform differential expression analysis

Perform differential expression analysis

## Usage

``` r
find_diffex_clones_between_corresponding_states(
  seu_path,
  corresponding_states_dictionary,
  large_clone_comparisons = large_clone_comparisons,
  numbat_rds_files = numbat_rds_files,
  location = "cis",
  scna_of_interest = "2p",
  w_scna = NULL,
  wo_scna = NULL
)
```

## Arguments

- seu_path:

  File path

- corresponding_states_dictionary:

  Parameter for corresponding states dictionary

- large_clone_comparisons:

  Parameter for large clone comparisons

- numbat_rds_files:

  File path

- location:

  Character string (default: "cis")

- scna_of_interest:

  Character string (default: "2p")

- w_scna:

  Parameter for w scna

- wo_scna:

  Parameter for wo scna

## Value

Differential expression results
