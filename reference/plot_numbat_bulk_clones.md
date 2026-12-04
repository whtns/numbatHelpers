# Render a numbat object's pseudobulk clone profiles at its selected round

Reads `bulk_clones` from a rebuilt `*_numbat.rds` and draws numbat's own
pseudobulk panel, optionally followed by an allele-only page showing the
phased-haplotype track. Both pages are titled with the consensus round
the object actually holds.

## Usage

``` r
plot_numbat_bulk_clones(
  numbat_rds_file,
  out_dir = "results/numbat_bulk_clones",
  manifest = "results/numbat_active_round.csv",
  allele_only_page = TRUE,
  segments = c("clone_geno", "consensus", "retest"),
  depth_histograms = TRUE,
  sqlite_path = "batch_hashes.sqlite",
  width = 14,
  height = 8
)
```

## Arguments

- numbat_rds_file:

  Path to a `*_numbat.rds` file.

- out_dir:

  Directory for the PDF.

- manifest:

  Round table (`sample_id` plus `selected_round` or `round`); used only
  to report the requested round alongside the one the object holds.
  Missing file is not an error.

- allele_only_page:

  Whether to append the allele/haplotype page.

- segments:

  Which colouring to use. `"clone_geno"` colours each clone only by the
  segments its phylogeny genotype (`GT_opt`) carries, so the panel
  agrees with the clone tree; `"consensus"` colours every clone by the
  consensus state; `"retest"` is numbat's own per-clone retest. See
  `R/numbat_bulk_colouring.R`.

- depth_histograms:

  Whether to draw a per-clone read-count histogram at the right of each
  clone's row. Needs round-correct clone membership; it is skipped (with
  a warning) when that is unavailable.

- sqlite_path:

  Metadata SQLite database holding `cell_qc_values`, read by
  [`get_sample_cell_depth()`](https://whtns.github.io/numbatHelpers/reference/get_sample_cell_depth.md)
  for the per-clone histograms.

- width, height:

  PDF dimensions in inches.

## Value

Path to the PDF, or `NA_character_` if nothing could be rendered.

## Details

Replaces
`retrieve_numbat_plot_type(convert_numbat_pngs(...), "bulk_clones_final.pdf")`,
which returns numbat's final round regardless of which round the object
was built at.
