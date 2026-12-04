# Subset an object by a metadata expression and save

Keeps cells for which `hypoxia_expr` is `TRUE`, optionally re-clusters,
and saves the result with `slug` in the file name.

## Usage

``` r
subset_seu_by_expression(
  seu_path,
  hypoxia_expr = NULL,
  run_hypoxia_clustering = FALSE,
  cluster_resolutions = seq(0.2, 1, by = 0.2),
  assay = "SCT",
  slug = "hypoxia_low",
  recompute_pca = FALSE
)
```

## Arguments

- seu_path:

  Path to a Seurat object saved as `.rds` (typically
  `*_filtered_seu.rds`).

- hypoxia_expr:

  Optional R expression (string) evaluated in `seu@meta.data` to subset
  cells, e.g. `"hypoxia_score < 0.5"`.

- run_hypoxia_clustering:

  If `TRUE` (and `hypoxia_expr` is set), re-cluster after subsetting.

- cluster_resolutions:

  Clustering resolutions used when re-clustering.

- assay:

  Seurat assay to use.

- slug:

  Short tag added to output file names.

- recompute_pca:

  Recompute PCA after subsetting.

## Value

The output path, or `NA_character_` for an `NA` input.

## See also

Other hypoxia:
[`load_and_save_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/load_and_save_hypoxia_score.md),
[`merge_hypoxia_with_diploid()`](https://whtns.github.io/numbatHelpers/reference/merge_hypoxia_with_diploid.md)
