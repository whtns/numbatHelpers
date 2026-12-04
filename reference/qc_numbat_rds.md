# Inspect one rebuilt numbat RDS: summary row plus a diagnostic PDF

Opens the RDS exactly once and reports what it actually contains – which
consensus round, whether that is the round the selection manifest asked
for, which components survived the build, and which canonical RB events
the segmentation carries. Optionally writes a three-page PDF – SCNA map,
called -segment table, phylo heatmap – so the object can be eyeballed. A
panel that fails to render is replaced by a page naming the error rather
than aborting.

## Usage

``` r
qc_numbat_rds(
  numbat_rds_file,
  out_dir = "results/numbat_round_qc",
  manifest = "results/numbat_active_round.csv",
  make_pdf = TRUE,
  width = 14,
  height = 8
)
```

## Arguments

- numbat_rds_file:

  Path to a `*_numbat.rds` file.

- out_dir:

  Directory for the diagnostic PDF.

- manifest:

  Round table (`sample_id` plus `selected_round` or `round`), e.g.
  `results/numbat_active_round.csv` for the t=1e-5 cohort.

- make_pdf:

  Whether to render the PDF. FALSE gives the table only.

- width, height:

  PDF dimensions in inches.

## Value

A one-row data.frame. `pdf` holds the PDF path (NA if not written).

## Details

Nothing here writes into `output/numbat_sridhar/`; the RDS is read-only.
