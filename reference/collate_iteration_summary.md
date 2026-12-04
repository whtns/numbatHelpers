# Collate one sample's numbat consensus rounds side by side

One column per complete consensus round, each stacking the
fig_s03a-style clone tree with segment labels, the numbat heatmap, the
waterfall (fig_s03a's second page – P(SCNA) per cell, faceted by
segment) and numbat's per-round bulk-clone panel, with the
round-invariant smoothed-expression heatmap as a full-width header. The
round the sample's `*_numbat.rds` actually holds is marked `[ACTIVE]`,
so what the pipeline currently uses sits next to the alternatives it was
chosen over.

## Usage

``` r
collate_iteration_summary(
  numbat_rds_file,
  numbat_plot_pdfs = NULL,
  eligible_samples_csv = "results/diploid_audit/rb_scna_triage_samples.csv",
  eligible_priority = "P1_sufficient",
  active_round_csv = "results/numbat_active_round.csv",
  metadata_tsv = "data/metadata.tsv",
  out_dir = "results/iteration_summaries",
  p_min = 0.9,
  line_width = 0.1,
  max_round = 12L,
  col_width = 1200L,
  density = 150,
  depth_histograms = TRUE,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- numbat_rds_file:

  One sample's `*_numbat.rds` path. Only its name and location are used;
  the object itself is never read, since each round is loaded from the
  run directory instead.

- numbat_plot_pdfs:

  Converted numbat PDFs for this sample, i.e. one branch of
  `large_numbat_pdfs`
  ([`convert_numbat_pngs()`](https://whtns.github.io/numbatHelpers/reference/convert_numbat_pngs.md)
  output). Supplies the per-round bulk-clone panels and the
  `exp_roll_clust.pdf` header. When absent, the raw PNGs in the run
  directory are used instead. Note round k's panel is
  `bulk_clones_<k+1>.pdf` (`bulk_clones_final.pdf` for the last round),
  not `bulk_clones_<k>.pdf` – see the note at the top of this file.

- eligible_samples_csv:

  Triage table; samples whose `best_priority` is not in
  `eligible_priority` return `NULL`. Read from the table rather than
  hardcoded so the scope follows the triage when it is rerun. Pass
  `NULL` to collate every sample.

- eligible_priority:

  Which `best_priority` values count as eligible.

- active_round_csv:

  Table of the round each object holds, used only for the `[ACTIVE]`
  mark.

- metadata_tsv:

  SRA table used to decode the sample's SRR run accession from its SRX
  (`Run` and `Experiment` columns). The cohort is keyed by SRX, but the
  thesis-era work is referred to by SRR, so both are put on the page.
  Pass `NULL` to omit the SRR label.

- out_dir:

  Where the PDF is written. Must not be under `output/`.

- p_min, line_width:

  Passed to
  [`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md);
  the defaults match the `numbat_heatmap_plots_*` targets so the panels
  are comparable.

- max_round:

  Highest round index to look for.

- col_width:

  Pixel width each round's column is scaled to. This is the file-size
  control: composited at native 300-DPI size a four-round collage
  reaches 230 MB, which is too slow to open for the eyeballing this
  exists to support.

- density:

  Rasterisation DPI for reading panels.

- depth_histograms:

  Whether each round's bulk panel gets a per-clone read-count histogram
  beside each row (see
  [`plot_bulks_with_depth()`](https://whtns.github.io/numbatHelpers/reference/plot_bulks_with_depth.md)).

- sqlite_path:

  Metadata SQLite database holding `cell_qc_values`.

## Value

Path to the written PDF, or `NULL` when the sample is not eligible or
has no complete round.

## Details

The heatmap needs neither a Seurat object nor the pipeline's clone
assignment:
[`plot_numbat()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat.md)
never touches its `myseu` argument, and the only thing
[`make_numbat_heatmaps()`](https://whtns.github.io/numbatHelpers/reference/make_numbat_heatmaps.md)
takes from a Seurat object is `cell`/`clone_opt` – which each round
already publishes as `clone_post_<k>.tsv`.
