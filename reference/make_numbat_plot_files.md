# Create a numbat-related plot visualization

Create a numbat-related plot visualization

## Usage

``` r
make_numbat_plot_files(
  seu_path,
  numbat_rds_files,
  cluster_dictionary,
  filter_expressions = NULL,
  clone_simplifications = NULL,
  extension = ""
)
```

## Arguments

- seu_path:

  File path

- numbat_rds_files:

  File path

- cluster_dictionary:

  Cluster information

- filter_expressions:

  Parameter for filter expressions

- clone_simplifications:

  Parameter for clone simplifications

- extension:

  Character string (default: "")

## Value

ggplot2 plot object
