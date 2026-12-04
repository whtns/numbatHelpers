# Integrate several tumours' numbat-annotated objects

Reads the numbat-annotated object of each sample in `kept_samples`,
integrates them with seuratTools and saves the result.

## Usage

``` r
seu_integrate_rbs(
  numbat_dir = "output/numbat_sridhar",
  kept_samples = c("SRX11133594", "SRX11133593", "SRX11133592"),
  cluster_dictionary = cluster_dictionary
)
```

## Arguments

- numbat_dir:

  Directory holding numbat output.

- kept_samples:

  Accessions to keep; `NULL` keeps all.

- cluster_dictionary:

  Per-sample cluster dictionary (see
  [`read_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_dictionary.md)).

## Value

The output path.

## See also

Other integration:
[`assemble_diploid_seu()`](https://whtns.github.io/numbatHelpers/reference/assemble_diploid_seu.md),
[`integration_by_scna_clones()`](https://whtns.github.io/numbatHelpers/reference/integration_by_scna_clones.md),
[`make_integrated_collage()`](https://whtns.github.io/numbatHelpers/reference/make_integrated_collage.md),
[`plot_seu_marker_heatmap_integrated()`](https://whtns.github.io/numbatHelpers/reference/plot_seu_marker_heatmap_integrated.md),
[`subset_seu_by_clones()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_clones.md)
