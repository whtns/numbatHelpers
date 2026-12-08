# numbatHelpers

Helpers for working with [numbat](https://kharchenkolab.github.io/numbat/) copy-number
results from single-cell RNA-seq of tumours, together with the Seurat objects of the same
cells. The package:

- finds numbat output and summarises the segments it called
- names subclones by their SCNAs (`1q+`, `16q-`) and stores those labels in SQLite
- draws numbat heatmaps and clone trees
- runs differential expression between related clones (genes in cis and in trans),
  followed by enrichment
- provides cell-type, QC and cell-cycle helpers, plus the figure and table builders of
  the retinoblastoma study

Most functions take file paths and return file paths, so they drop straight into a
[targets](https://docs.ropensci.org/targets/) pipeline. This is how
`external_rb_scrnaseq_proj` uses them.

## Install

```r
# from the lab checkout (what external_rb_scrnaseq_proj does)
devtools::install_local("/project2/cobrinik_1090/rpkgs/numbat_helpers", upgrade = "never")

# or from GitHub
remotes::install_github("whtns/numbatHelpers")
```

`pan_cancer_scna_proj` does not use the installed copy. It loads a pinned commit from its
own `rlib/` (see `config/numbat_helpers_sha.txt` there). Changes here reach it only when
that pin is moved.

## Quick start

The package ships a small numbat result for one made-up sample (60 cells, 3 clones):

```r
library(numbatHelpers)

numbat_dir <- numbatHelpers_example()
nb_files   <- retrieve_numbat_rds_files(numbat_dir)   # named by accession
nb         <- readRDS(nb_files[["SRX0000001"]])

numbat_scna_table(nb)                                 # segments, arms, cell fractions

simp   <- list(SRX0000001 = compute_clone_simplifications(nb_files[["SRX0000001"]]))
labels <- build_clone_labels(nb_files, simp)          # one row per clone, e.g. "3q- 16q-"
labels

db <- tempfile(fileext = ".sqlite")
write_clone_labels_db(labels, yaml_md5 = "example", sqlite_path = db)
read_clone_labels(sqlite_path = db)
```

The vignette has more: `vignette("getting-started", package = "numbatHelpers")`.

## What it looks like

`plot_numbat_scna_map(nb)` draws the bundled example's SCNAs, one panel per
chromosome, with the canonical retinoblastoma windows shaded:

![SCNA map of the example sample](man/figures/scna-map.png)

`vignette("plotting", package = "numbatHelpers")` covers the other plots.

## Function families

| Family | Start with |
|---|---|
| numbat I/O | `retrieve_numbat_rds_files()`, `numbatHelpers_example()`, `make_all_numbat_plots()` |
| clone labels and SCNA tables | `numbat_scna_table()`, `compute_clone_simplifications()`, `build_clone_labels()`, `read_clone_labels()`, `add_scna_labels()` |
| heatmaps and clone trees | `make_numbat_heatmaps()`, `plot_clone_tree()`, `save_clone_tree_from_path()`, `plot_seu_marker_heatmap()` |
| differential expression | `find_diffex_clones()`, `find_diffex_bw_clones_for_each_cluster()` |
| enrichment | `enrichment_analysis()`, `enrich_by_cluster()` |
| Seurat QC and filtering | `filter_sample_qc()`, `filter_cluster_save_seu()` |
| cell types | `annotate_celltype_m2()` |
| hypoxia, integration, cell cycle | see the reference index |
| paper figures and tables | `plot_fig_*()`, `make_table_s*()` |

`?numbatHelpers` lists the main steps. Each help page links to the rest of its family.

## Conventions

- **Sample ids:** these are SRA accessions (`SRR…`/`SRX…`), parsed from file names, so
  keep the accession in every file name.
- **`NA` paths:** an `NA` path means "nothing to do for this sample". Most functions
  return `NA` for it rather than failing, so one sample cannot stop a pipeline.
- **Default output locations:** several functions use `batch_hashes.sqlite` in the
  working directory (argument `sqlite_path`) and write under `results/`.
- **Deprecated functions:** these still work but warn when called directly, and each
  help page names its replacement.

## Documentation site

The pkgdown site is at <https://whtns.github.io/numbatHelpers/>. GitHub Actions
(`.github/workflows/pkgdown.yaml`) rebuilds it on every push to `main`. To build it
locally, run `pkgdown::build_site()`, which writes to `docs/`.
