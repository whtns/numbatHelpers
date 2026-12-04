# Combine per-sample Numbat PDFs from the results directory into one file

Combine per-sample Numbat PDFs from the results directory into one file

## Usage

``` r
reroute_done_to_results_pdf(numbat_rds_file, label = "")
```

## Arguments

- numbat_rds_file:

  Path to a Numbat RDS file; sample ID is extracted from the filename.

- label:

  Suffix appended before ".pdf" in the output filename.

## Value

Path to the combined PDF.
