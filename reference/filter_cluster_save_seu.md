# Add numbat clones to a Seurat object, filter, re-cluster and save

Adds numbat `clone_opt`/`GT_opt` to the sample's unfiltered object,
applies the filters, re-clusters and saves the filtered object. Returns
`NA` if the sample has no unfiltered object or the numbat result lacks
clone calls.

## Usage

``` r
filter_cluster_save_seu(
  numbat_rds_file,
  seus,
  cluster_dictionary,
  large_clone_simplifications,
  filter_expressions = NULL,
  cells_to_remove,
  extension = "",
  leiden_cluster_file = "results/adata_filtered_metadata_0.25.csv",
  ...
)
```

## Arguments

- numbat_rds_file:

  Path to one numbat result saved as `.rds` (`*_numbat.rds`).

- seus:

  Character vector of unfiltered Seurat `.rds` paths.

- cluster_dictionary:

  Per-sample cluster dictionary (see
  [`read_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_dictionary.md)).

- large_clone_simplifications:

  Named list (per sample) mapping numbat segment ids to SCNA labels, as
  from
  [`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md).

- filter_expressions:

  Optional filter expressions applied to the metadata.

- cells_to_remove:

  Per-sample cells to remove (see
  [`read_cells_to_remove()`](https://whtns.github.io/numbatHelpers/reference/read_cells_to_remove.md)).

- extension:

  Suffix added to output file names.

- leiden_cluster_file:

  CSV with Leiden clusters from scanpy.

- ...:

  Passed on to the underlying function.

## Value

The path of the filtered object, or `NA_character_`.

## See also

Other Seurat QC and filtering:
[`drop_bad_cells()`](https://whtns.github.io/numbatHelpers/reference/drop_bad_cells.md),
[`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md),
[`generate_filtering_cell_counts()`](https://whtns.github.io/numbatHelpers/reference/generate_filtering_cell_counts.md),
[`plot_feature_in_seu()`](https://whtns.github.io/numbatHelpers/reference/plot_feature_in_seu.md),
[`plot_plae_celltype_expression()`](https://whtns.github.io/numbatHelpers/reference/plot_plae_celltype_expression.md),
[`plot_study_cell_stats()`](https://whtns.github.io/numbatHelpers/reference/plot_study_cell_stats.md),
[`read_cells_to_remove()`](https://whtns.github.io/numbatHelpers/reference/read_cells_to_remove.md)
