# Keep the two clones of an SCNA comparison

Subsets `seu` to the two clones named in the `scna_of_interest`
comparison of `sample_id` and optionally to cells passing `filter_expr`.

## Usage

``` r
subset_seu_by_clones(
  seu,
  sample_id,
  scna_of_interest = "1q",
  clone_comparisons,
  filter_expr = NULL
)
```

## Arguments

- seu:

  A Seurat object.

- sample_id:

  Sample identifier (e.g. `"SRX10264523"`).

- scna_of_interest:

  SCNA (e.g. `"1q"`, `"16q"`) whose clone comparison is used.

- clone_comparisons:

  Named list (per sample) of clone comparisons such as `"2_v_1_1q+"`.

- filter_expr:

  Optional expression (string) evaluated in `seu@meta.data`.

## Value

The subset Seurat object.

## See also

Other integration:
[`assemble_diploid_seu()`](https://whtns.github.io/numbatHelpers/reference/assemble_diploid_seu.md),
[`integration_by_scna_clones()`](https://whtns.github.io/numbatHelpers/reference/integration_by_scna_clones.md),
[`make_integrated_collage()`](https://whtns.github.io/numbatHelpers/reference/make_integrated_collage.md),
[`plot_seu_marker_heatmap_integrated()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_integrated.md),
[`seu_integrate_rbs()`](https://whtns.github.io/numbatHelpers/reference/seu_integrate_rbs.md)
