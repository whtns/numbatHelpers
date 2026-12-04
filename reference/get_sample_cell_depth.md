# Per-cell sequencing depth for one sample, from the QC database

Per-cell sequencing depth for one sample, from the QC database

## Usage

``` r
get_sample_cell_depth(
  sample_id,
  sqlite_path = "batch_hashes.sqlite",
  stage_pattern = "/[A-Z]{3}[0-9]+_seu\\.rds$"
)
```

## Arguments

- sample_id:

  Sample accession.

- sqlite_path:

  Path to the metadata SQLite database.

- stage_pattern:

  Regex picking the processing stage to report. The default matches the
  unfiltered `<sample>_seu.rds`, which is the cell set numbat is run on.

## Value

A data frame with `cell`, `nCount_gene`, `nFeature_gene`, `percent_mt`,
or a zero-row frame when the sample is not in the database.
