# Filter data based on specified criteria

Filter data based on specified criteria

## Usage

``` r
annotate_filter_reason(
  seu,
  sample_id,
  cluster_dictionary,
  cells_to_remove = NULL,
  mito_threshold = 10,
  nCount_threshold = 1000,
  nFeature_threshold = 1000,
  keep_ungenotyped = TRUE
)
```

## Arguments

- seu:

  A Seurat object with numbat clones added.

- sample_id:

  Sample id.

- cluster_dictionary:

  Cluster information

- cells_to_remove:

  Cell identifiers or information

- mito_threshold:

  Maximum percent mitochondrial reads.

- nCount_threshold:

  Minimum UMI count.

- nFeature_threshold:

  Minimum number of genes detected.

- keep_ungenotyped:

  If `TRUE`, cells numbat did not genotype are not marked for removal.

## Value

Modified Seurat object
