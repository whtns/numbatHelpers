# Create a heatmap visualization

Create a heatmap visualization

## Usage

``` r
plot_corresponding_clusters_diffex_heatmaps(
  diffex_list,
  seu_path,
  corresponding_states_dictionary,
  large_clone_comparisons,
  numbat_rds_files = numbat_rds_files,
  location = "all"
)
```

## Arguments

- diffex_list:

  Parameter for diffex list

- seu_path:

  File path

- corresponding_states_dictionary:

  Parameter for corresponding states dictionary

- large_clone_comparisons:

  Parameter for large clone comparisons

- numbat_rds_files:

  File path

- location:

  Character string (default: "all")

## Value

ggplot2 plot object
