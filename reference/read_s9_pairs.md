# Read the Fig. S9 clone pairs

Read the Fig. S9 clone pairs

## Usage

``` r
read_s9_pairs(
  pages_csv,
  seu_dir = "output/seurat",
  nb_dir = "output/numbat_t1e5"
)
```

## Arguments

- pages_csv:

  results/fig_s9_t1e5/fig_s9_pages.csv

- seu_dir:

  Directory of the \_filtered_seu.rds objects

- nb_dir:

  numbat t=1e-5 output directory

## Value

One row per S9 panel, with clone_with, clone_without, key, n_scna,
seu_path, clone_post and joint_post paths
