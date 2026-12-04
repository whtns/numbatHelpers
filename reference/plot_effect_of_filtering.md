# Create a plot visualization

Create a plot visualization

## Usage

``` r
plot_effect_of_filtering(
  unfiltered_seu_path,
  filtered_seu_path = NULL,
  group.by = "gene_snn_res.0.2",
  cluster_dictionary,
  mito_threshold = c(5, 10),
  nCount_threshold = c(500, 1000),
  nFeature_threshold = c(500, 1000),
  low_hypoxia_seu_path = NULL,
  high_hypoxia_seu_path = NULL,
  nb_paths = NULL,
  clone_simplifications = NULL,
  plot_path = NULL
)
```

## Arguments

- unfiltered_seu_path:

  File path

- filtered_seu_path:

  File path

- group.by:

  Character string (default: "gene_snn_res.0.2")

- cluster_dictionary:

  Cluster information

- mito_threshold:

  Mitochondrial-percent thresholds to compare.

- nCount_threshold:

  UMI-count thresholds to compare.

- nFeature_threshold:

  Gene-count thresholds to compare.

- low_hypoxia_seu_path:

  Optional path to the low-hypoxia object, drawn as an extra step.

- high_hypoxia_seu_path:

  Optional path to the high-hypoxia object.

- nb_paths:

  numbat RDS paths (numbat_rds_files); used for the clone tree on the
  marker-heatmap pages

- clone_simplifications:

  large_clone_simplifications list for the marker-heatmap pages

- plot_path:

  File path

## Value

ggplot2 plot object
