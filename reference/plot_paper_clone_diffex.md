# Clone differential expression within each cell-state cluster (Fig. S13, S19, S24)

w_scna vs wo_scna within each `clusters` level, cis genes (inside the
samples' SCNA segments on the chromosome) as a dot plot, ORA enrichment
per cluster. Gains keep genes up in w_scna; losses keep both directions.

## Usage

``` r
plot_paper_clone_diffex(
  seu_path,
  nb_paths,
  scna,
  plot_path = paste0("results/fig_", scna, "_clone_diffex_within_clusters.pdf"),
  table_path = paste0("results/table_", scna, "_clone_diffex_enrichment.csv"),
  p_val_adj_max = 0.1,
  min_log2fc = 0.5,
  min_cells = 20,
  drop_phases = "other",
  min_recurrence = 1,
  max_genes = Inf
)
```

## Arguments

- seu_path:

  Annotated integrated object

- nb_paths:

  Numbat RDS paths of the integration samples

- scna:

  "1q", "2p", "6p" or "16q"

- plot_path, table_path:

  Outputs

- p_val_adj_max, min_log2fc:

  Filters

- min_cells:

  Clusters with fewer cells in either group are skipped

- drop_phases:

  Cell states left out of the tests (contaminant/artifact clusters)

- min_recurrence, max_genes:

  The cis dot plot shows genes significant in at least `min_recurrence`
  tested clusters, at most `max_genes` of them (most recurrent first,
  then by mean \|log2FC\|); every gene stays in the \_genes.csv table

## Value

list(plot, table)
