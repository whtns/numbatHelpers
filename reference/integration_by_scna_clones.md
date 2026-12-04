# Integrate samples restricted to the clones of one SCNA

Reads the objects, keeps the two clones of the `scna_of_interest`
comparison in each (via
[`subset_seu_by_clones()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_clones.md)),
integrates them with seuratTools and re-clusters.

## Usage

``` r
integration_by_scna_clones(
  seu_paths,
  scna_of_interest = "1q",
  clone_comparisons,
  ...
)
```

## Arguments

- seu_paths:

  Character vector (or list) of Seurat `.rds` paths; sample ids are
  parsed from the `SRR`/`SRX` accession in each path.

- scna_of_interest:

  SCNA (e.g. `"1q"`, `"16q"`) whose clone comparison is used.

- clone_comparisons:

  Named list (per sample) of clone comparisons such as `"2_v_1_1q+"`.

- ...:

  Passed on to the underlying function.

## Value

The path of the saved integrated object.

## See also

Other integration:
[`assemble_diploid_seu()`](https://whtns.github.io/numbatHelpers/reference/assemble_diploid_seu.md),
[`make_integrated_collage()`](https://whtns.github.io/numbatHelpers/reference/make_integrated_collage.md),
[`plot_seu_marker_heatmap_integrated()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_integrated.md),
[`seu_integrate_rbs()`](https://whtns.github.io/numbatHelpers/reference/seu_integrate_rbs.md),
[`subset_seu_by_clones()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_clones.md)
