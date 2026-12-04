# Plot UMAP and feature plots for a diploid Seurat object and save to PDF

Plot UMAP and feature plots for a diploid Seurat object and save to PDF

## Usage

``` r
plot_diploid_seu_umaps(
  diploid_seu,
  celltype_markers,
  out_path = NULL,
  use_integrated_clusters = FALSE,
  include_batch_series = TRUE
)
```

## Arguments

- diploid_seu:

  Path to diploid Seurat RDS file

- celltype_markers:

  Named list of celltype -\> gene vectors

- out_path:

  Output PDF path

- use_integrated_clusters:

  Logical (default: FALSE). If TRUE, plot integrated_snn_res.0.2 instead
  of gene_snn_res.0.2

- include_batch_series:

  Logical (default: TRUE). If TRUE, create serial batch plots where each
  batch is colored and others grayed

## Value

Path to the saved PDF
