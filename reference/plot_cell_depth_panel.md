# Draw the per-sample sequencing-depth panel

Two matching log-scaled histograms side by side: reads per cell
(`nCount_gene`) and genes detected per cell (`nFeature_gene`). Each
marks the pipeline's own filter threshold
([`filter_sample_qc()`](https://whtns.github.io/numbatHelpers/reference/filter_sample_qc.md)
keeps `nCount_gene > 1000 & nFeature_gene > 1000`) and the sample
median, and is subtitled with the median, the minimum and the fraction
of cells below the line.

## Usage

``` r
plot_cell_depth_panel(
  sample_id,
  out_dir = "results/cell_depth",
  sqlite_path = "batch_hashes.sqlite",
  threshold = 1000,
  feature_threshold = 1000,
  width = 11,
  height = 4
)
```

## Arguments

- sample_id:

  Sample accession.

- out_dir:

  Directory for the PDF.

- sqlite_path:

  Path to the metadata SQLite database.

- threshold:

  The count threshold to mark. Defaults to the pipeline's own.

- feature_threshold:

  The genes-detected threshold to mark. Defaults to the pipeline's own.

- width, height:

  PDF dimensions in inches.

## Value

Path to the PDF, or `NA_character_` when the sample has no QC rows.
