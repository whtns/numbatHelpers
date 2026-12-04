# Calculate hypoxia score and add to Seurat metadata

Compute a hypoxia module score using MSigDB HALLMARK_HYPOXIA genes and a
small mitochondrial gene set, then store a rescaled `hypoxia_score` in
`seu@meta.data`.

## Usage

``` r
plot_hypoxia_gene_heatmap(
  seu_path,
  group.by = "gene_snn_res.0.2",
  n_genes = 30
)
```

## Arguments

- seu_path:

  Path to a Seurat `.rds`; `NA` returns `NA`.

- group.by:

  Metadata column holding the cluster assignment.

- n_genes:

  Number of hypoxia genes shown.

## Value

The input Seurat object with `hypoxia`, `MT`, and `hypoxia_score` added
to `@meta.data`.
