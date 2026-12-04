# Combine per-sample subtype violin plots

Collates subtype-score violin plots into
`results/all_subtype_scores.pdf`.

## Usage

``` r
compile_subtype_violins(
  interesting_samples,
  subtype_violins,
  selected_samples = c("SRX10264519", "SRX10264520", "SRX10264525", "SRX10264526",
    "SRX11133594", "SRX11133593", "SRX11133592", "SRX11133585", "SRX14116944")
)
```

## Arguments

- interesting_samples:

  Sample ids, in the same order as `subtype_violins`.

- subtype_violins:

  List of per-sample violin plot lists.

- selected_samples:

  Accessions to include; `NULL` includes all.

## Value

The output PDF path(s).

## See also

Other paper figures and tables:
[`make_table_s09()`](https://whtns.github.io/numbatHelpers/reference/make_table_s09.md),
[`make_table_s10()`](https://whtns.github.io/numbatHelpers/reference/make_table_s10.md),
[`montage_images()`](https://whtns.github.io/numbatHelpers/reference/montage_images.md),
[`plot_fig_01()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_01.md),
[`plot_fig_02()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_02.md),
[`plot_fig_04_05_panels()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_04_05_panels.md),
[`plot_fig_09_10()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_09_10.md)
