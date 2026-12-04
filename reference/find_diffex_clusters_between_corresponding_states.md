# Perform differential expression analysis

Perform differential expression analysis

## Usage

``` r
find_diffex_clusters_between_corresponding_states(
  seu_path,
  corresponding_states_dictionary,
  large_clone_comparisons = large_clone_comparisons,
  numbat_rds_files = numbat_rds_files,
  location = "cis"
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

## Value

Differential expression results
