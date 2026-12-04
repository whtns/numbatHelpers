# Label the clusters of a paper integration with cell states

Takes the `paperint_<scna>` labels (read_paper_cluster_order()), adds
`phase_level` and `clusters` ("\_", ordered by phase then stored order),
and writes the integrated object and one object per batch to `out_dir`.
The same cluster order is registered in the sqlite `cluster_orders`
table under each written file name, which is how
make_clone_distribution_figure() finds it.

## Usage

``` r
annotate_integrated_states(
  seu_path,
  scna,
  cluster_order = read_paper_cluster_order(scna, sqlite_path),
  out_dir = file.path("output/seurat", paste0("integrated_filtered_", scna)),
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- seu_path:

  Path to the integrated Seurat object

- scna:

  "1q", "2p", "6p" or "16q"

- cluster_order:

  Output of read_paper_cluster_order(scna)

- out_dir:

  Output directory

- sqlite_path:

  Hash database

## Value

Named character vector of written paths, the integrated object first
