# Tile images into one PDF

Reads images with magick and writes a montage to
`results/<numbat_dir>/<sample_id>_<label>.pdf`.

## Usage

``` r
montage_images(
  plot_files,
  sample_id,
  numbat_dir = "numbat_sridhar",
  tile = "6",
  label = "montage"
)
```

## Arguments

- plot_files:

  Image or PDF files to tile.

- sample_id:

  Sample identifier (e.g. `"SRX10264523"`).

- numbat_dir:

  Directory holding numbat output.

- tile:

  magick tile geometry, e.g. `"6"` or `"4x"`.

- label:

  Text inserted into the output file name.

## Value

The output PDF path.

## See also

Other paper figures and tables:
[`compile_subtype_violins()`](https://whtns.github.io/numbatHelpers/reference/compile_subtype_violins.md),
[`make_table_s09()`](https://whtns.github.io/numbatHelpers/reference/make_table_s09.md),
[`make_table_s10()`](https://whtns.github.io/numbatHelpers/reference/make_table_s10.md),
[`plot_fig_01()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_01.md),
[`plot_fig_02()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_02.md),
[`plot_fig_04_05_panels()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_04_05_panels.md),
[`plot_fig_09_10()`](https://whtns.github.io/numbatHelpers/reference/plot_fig_09_10.md)
