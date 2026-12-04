# Build a cohort object of diploid cells

Takes the diploid (numbat `GT_opt` empty) tumour cells from each
filtered object, plus photoreceptor precursors if requested, and merges
or integrates them. A sample that fails is skipped with a message rather
than stopping the build.

## Usage

``` r
assemble_diploid_seu(
  filtered_seus_paths,
  out_path = "output/seurat/diploid_seu.rds",
  integrate = TRUE,
  include_pr_precursor = TRUE
)
```

## Arguments

- filtered_seus_paths:

  Character vector or list of filtered Seurat `.rds` paths; `NA` entries
  are skipped.

- out_path:

  Where to save the result.

- integrate:

  If `TRUE`, integrate the samples; otherwise merge them.

- include_pr_precursor:

  If `TRUE`, also keep photoreceptor-precursor cells.

## Value

The path of the saved object (`out_path`).

## See also

Other integration:
[`integration_by_scna_clones()`](https://whtns.github.io/numbatHelpers/reference/integration_by_scna_clones.md),
[`make_integrated_collage()`](https://whtns.github.io/numbatHelpers/reference/make_integrated_collage.md),
[`plot_seu_marker_heatmap_integrated()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_integrated.md),
[`seu_integrate_rbs()`](https://whtns.github.io/numbatHelpers/reference/seu_integrate_rbs.md),
[`subset_seu_by_clones()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_clones.md)
