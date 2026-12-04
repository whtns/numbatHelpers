# Figure 2

Draws manuscript Figure 2: numbat phylo heatmap, clone tree and
per-cluster panels.

## Usage

``` r
plot_fig_02(
  seu_path,
  numbat_rds_files,
  large_clone_simplifications,
  plot_path = NULL,
  clone_labels_hash = NULL,
  sqlite_path = "batch_hashes.sqlite",
  read_depth = FALSE
)
```

## Arguments

- seu_path:

  Path to a Seurat object saved as `.rds` (typically
  `*_filtered_seu.rds`).

- numbat_rds_files:

  Character vector of numbat `.rds` paths, one per sample.

- large_clone_simplifications:

  Named list (per sample) mapping numbat segment ids to SCNA labels, as
  from
  [`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md).

- plot_path:

  Output file path for the plot.

- clone_labels_hash:

  Value of the `clone_labels_sqlite` target; only used to trigger
  rebuilds.

- sqlite_path:

  Path to the project SQLite database (`batch_hashes.sqlite`).

- read_depth:

  If `TRUE`, add panels coloured by `nCount_gene` (written to
  `results/fig_02_t1e5_depth/`).

## Value

The output PDF path, or `NA_character_` for an `NA` input.

## See also

Other paper figures and tables:
[`compile_subtype_violins()`](https://whtns.github.io/numbatHelpers/reference/compile_subtype_violins.md),
[`make_table_s09()`](https://whtns.github.io/numbatHelpers/reference/make_table_s09.md),
[`make_table_s10()`](https://whtns.github.io/numbatHelpers/reference/make_table_s10.md),
[`montage_images()`](https://whtns.github.io/numbatHelpers/reference/montage_images.md),
[`plot_fig_01()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_01.md),
[`plot_fig_04_05_panels()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_04_05_panels.md),
[`plot_fig_09_10()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_09_10.md)
