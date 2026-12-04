# Simulate filtering pipeline on per-cell metadata and return staged cell counts

Pure dplyr operation on the tibble from extract_filter_metadata. No
Seurat I/O. Stages mirror the four snapshots used by
plot_filtering_timeline.

## Usage

``` r
apply_filter_criteria(
  filter_meta,
  mito_threshold = 10,
  nCount_threshold = 1000,
  nFeature_threshold = 1000,
  include_cluster_removal = FALSE,
  include_malat1_removal = FALSE,
  include_manual_removal = TRUE,
  include_celltype_removal = TRUE,
  include_clone_na_removal = FALSE
)
```

## Arguments

- filter_meta:

  Tibble from extract_filter_metadata (one row per cell).

- mito_threshold:

  Maximum percent.mt to retain (default 10).

- nCount_threshold:

  Minimum nCount_gene to retain (default 1000).

- nFeature_threshold:

  Minimum nFeature_gene to retain (default 1000).

- include_cluster_removal:

  Logical; apply cluster_remove_flag step (default TRUE).

- include_malat1_removal:

  Logical; remove MALAT1 cluster cells (default TRUE).

- include_manual_removal:

  Logical; apply manual exclusion list (default TRUE).

- include_celltype_removal:

  Logical; drop cells whose per-cell M2 call is rod, bipolar, RBC or
  microglia (default TRUE, \#54).

- include_clone_na_removal:

  Remove cells without a numbat clone (off since ungenotyped cells are
  kept).

## Value

A tibble with columns: stage, scna, n_cells, pct_remaining.
pct_remaining is the percentage of the pre-filter total at that stage.
