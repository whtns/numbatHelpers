# Draw numbat's standard plots for one run

For each iteration, writes the bulk-clone, bulk-subtree, expression and
phylo-heatmap PNGs into `numbat_dir`.

## Usage

``` r
make_all_numbat_plots(
  numbat_dir,
  num_iter = 2,
  min_LLR = 2,
  genome = "hg38",
  init_k = 3,
  gtf = gtf_hg38,
  overwrite = FALSE
)
```

## Arguments

- numbat_dir:

  One sample's numbat output directory.

- num_iter:

  Number of numbat iterations to plot.

- min_LLR:

  Minimum log-likelihood ratio for a segment to be shown.

- genome:

  Genome build (`"hg38"` or `"hg19"`).

- init_k:

  Initial number of clusters used in the run.

- gtf:

  Gene annotation (numbat `gtf_hg38`).

- overwrite:

  Overwrite existing plots.

## Value

Called for its side effects (PNG files).

## See also

Other numbat I/O:
[`numbatHelpers_example()`](https://whtns.github.io/numbatHelpers/reference/numbatHelpers_example.md),
[`retrieve_numbat_rds_files()`](https://whtns.github.io/numbatHelpers/reference/retrieve_numbat_rds_files.md)
