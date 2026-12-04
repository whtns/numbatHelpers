# Filter data based on specified criteria

Filter data based on specified criteria

## Usage

``` r
prep_unfiltered_seu(
  numbat_rds_file,
  cluster_dictionary,
  large_clone_simplifications,
  filter_expressions = NULL,
  cells_to_remove = NULL,
  extension = ""
)
```

## Arguments

- numbat_rds_file:

  File path

- cluster_dictionary:

  Cluster information

- large_clone_simplifications:

  Parameter for large clone simplifications

- filter_expressions:

  Parameter for filter expressions

- cells_to_remove:

  Cell identifiers or information

- extension:

  Character string (default: "")

## Value

Modified Seurat object
