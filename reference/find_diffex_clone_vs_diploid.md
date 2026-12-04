# Differential expression of one tumor clone against the aggregated diploid object

For tumors with no usable within-sample contrast – every tumor clone
carries the RB SCNA, or the diploid clone is too small – the only
available comparator is the cohort-level diploid object built by
[`assemble_diploid_seu()`](https://whtns.github.io/numbatHelpers/reference/assemble_diploid_seu.md).
This runs that comparison with the same test and annotation as
[`find_diffex_clones()`](https://whtns.github.io/numbatHelpers/reference/find_diffex_clones.md)
/
[`make_clone_comparison()`](https://whtns.github.io/numbatHelpers/reference/make_clone_comparison.md):
`FindMarkers(test.use = "wilcox", assay = "gene")`, then genes split
into `cis` (inside the clone's RB SCNA segments) and `trans` (everything
else).

## Usage

``` r
find_diffex_clone_vs_diploid(
  seu_path,
  diploid_seu_path,
  numbat_rds_file = NULL,
  clone,
  rb_segs = character(0),
  exclude_own_cells = TRUE,
  min_cells = 50L,
  logfc_threshold = 0.1,
  out_dir = "results/diploid_reference_diffex"
)
```

## Arguments

- seu_path:

  Path to the tumor's low-hypoxia Seurat object.

- diploid_seu_path:

  Path to the aggregated diploid object.

- numbat_rds_file:

  Path to the sample's numbat rds, for segment coordinates. If NULL or
  unreadable, every gene is reported as `trans`.

- clone:

  Clone number (`clone_opt`) standing in for the tumor.

- rb_segs:

  Segment ids of the clone's RB SCNAs, used for the cis split. Matched
  against `joint_post$seg`, falling back to `segs_consensus$seg_cons`.

- exclude_own_cells:

  Drop the tumor's own cells from the reference (leave-one-out), so
  every tumor is compared against other donors only.

- min_cells:

  Refuse to run when either side has fewer than this.

- logfc_threshold:

  Passed to
  [`Seurat::FindMarkers()`](https://satijalab.org/seurat/reference/FindMarkers.html).

- out_dir:

  Directory for the result CSV.

## Value

Path to the CSV, or NULL when the comparison could not be run.

## Details

Integration is deliberately NOT run. It is needed for the UMAP figures,
not for a Wilcoxon test on log-normalised counts, and it is the
expensive step. The two cell sets are merged at the counts level and
normalised together.

What this comparison is: the SCNA effect confounded with donor and
batch. The tumor cells come from one sample and the reference from
others, so there is no design in which those separate. Read it as
tumor-versus-normal with the named SCNAs among the differences.
