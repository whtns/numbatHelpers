# Extract per-cell filtering metadata from an unfiltered Seurat RDS

Reads the unfiltered Seurat object (output of prep_unfiltered_seu, which
already contains clone_opt, GT_opt, gene_snn_res.0.2, abbreviation, and
scna metadata) and returns a flat tibble of per-cell filtering flags. No
SCTransform, PCA, UMAP, or marker detection is performed.

## Usage

``` r
extract_filter_metadata(
  seu_path,
  cluster_dictionary,
  cells_to_remove,
  large_clone_simplifications
)
```

## Arguments

- seu_path:

  Path to an unfiltered Seurat RDS (element of unfiltered_seus target).

- cluster_dictionary:

  Named list of per-sample tibbles with columns gene_snn_res.0.2,
  abbreviation, remove.

- cells_to_remove:

  Named list of per-sample tibbles with a "cell" column listing manually
  excluded barcodes.

- large_clone_simplifications:

  Named list of per-sample SCNA simplification vectors (passed through
  to identify sample_id only; not used for metadata derivation since
  scna is already in the unfiltered object).

## Value

A tibble with one row per cell and columns: cell, sample_id,
nCount_gene, nFeature_gene, percent.mt, clone_opt_is_na, cluster,
abbreviation, cluster_remove_flag, is_malat1, in_manual_exclude, scna.
