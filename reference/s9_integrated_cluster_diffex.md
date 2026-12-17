# With-vs-without diffex inside each cluster of an S9 integration

\(a\) per tumor: Wilcoxon in each (cluster, tumor) with at least
`min_cells` per clone; gene locations from that tumor's own differing
segments. (b) pseudobulk: per cluster with at least `min_tumors`
qualifying tumors, gene counts summed per tumor x clone, DESeq2 ~
tumor + group (Wald, with vs without). Also cluster "all" (every cell).
n_tumors_cis = tumors in which the gene is cis. Also writes the cell
table (UMAP, clusters, group, tumor) for the plots.

## Usage

``` r
s9_integrated_cluster_diffex(
  seu_path,
  group_tbl,
  min_cells = 20,
  min_tumors = 2,
  out_dir = "results/fig_s9_t1e5/integrated",
  resolution = NULL
)
```

## Arguments

- seu_path:

  Output of integrate_s9_group()

- group_tbl:

  Rows of make_s9_integration_groups() for that group

- min_cells, min_tumors:

  Thresholds

- out_dir:

  Output directory

- resolution:

  NULL (default: the clusters stored by integrate_s9_group(),
  integrated_snn_res.0.4) or another integrated_snn_res.; clusters are
  then re-assigned and phase-labelled at that resolution

## Value

Paths: per_tumor, pseudobulk, counts and cells files
