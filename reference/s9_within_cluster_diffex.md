# Within-cluster diffex of every S9 pair of one tumor

Clusters are `resolution` of the filtered object, phase-labelled with
assign_auto_phase_clusters(). In each cluster where both clones have at
least `min_cells` cells, the clone with the SCNA is tested against its
comparison clone (Wilcoxon, assay gene, logfc.threshold 0, min.pct 0.05,
as the whole-sample S9 diffex).

## Usage

``` r
s9_within_cluster_diffex(
  pairs,
  resolution = "SCT_snn_res.0.4",
  min_cells = 20,
  out_dir = "results/fig_s9_t1e5/cluster_diffex",
  recluster_missing = FALSE
)
```

## Arguments

- pairs:

  Rows of read_s9_pairs() for one sample

- resolution:

  Cluster column (default SCT_snn_res.0.4)

- min_cells:

  Minimum cells per clone in a cluster

- out_dir:

  Output directory

## Value

Paths: per pair, the diffex CSV (.csv) and the cell-count CSV
(\_counts.csv)
