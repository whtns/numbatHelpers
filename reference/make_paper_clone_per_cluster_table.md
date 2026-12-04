# % of w_scna / wo_scna cells per cell-state cluster (Table S10A-C)

make_table_s07() on the annotated integration, leaving out `drop_phases`
clusters (contaminant/artifact states) before the percentages are taken.

## Usage

``` r
make_paper_clone_per_cluster_table(seu_path, table_path, drop_phases = "other")
```

## Arguments

- seu_path:

  Annotated integrated object

- table_path:

  Output CSV

- drop_phases:

  Cell states left out

## Value

table_path
