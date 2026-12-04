# Build the cluster dictionary from marker genes

Drop-in replacement for
[`read_cluster_dictionary()`](https://whtns.github.io/numbatHelpers/reference/read_cluster_dictionary.md):
returns a named list of tibbles (one per sample_id) with columns
`sample_id`, `abbreviation`, `gene_snn_res.0.2`, `remove`.

## Usage

``` r
build_cluster_dictionary(
  seu_files,
  sqlite_path = "batch_hashes.sqlite",
  malat1_rank_max = 5,
  top_n = 10,
  remove_programs = c("rod", "APOE", "low_qual", "MALAT1"),
  write_audit_dir = NULL,
  compare_to = NULL,
  .db_ready = NULL
)
```

## Arguments

- seu_files:

  Named (by sample id) character vector of base unfiltered seurat .rds
  paths (e.g. the `all_seu_files` target).

- sqlite_path:

  Path to batch_hashes.sqlite.

- malat1_rank_max, top_n:

  Passed to
  [`classify_cluster_abbreviation()`](https://whtns.github.io/numbatHelpers/reference/classify_cluster_abbreviation.md).

- remove_programs:

  Abbreviations whose clusters get `remove = "1"`.

- write_audit_dir:

  If non-NULL, write `cluster_dictionary_auto.tsv` and a discrepancy
  report (vs `compare_to`) into this directory.

- compare_to:

  Optional path to the previous hand dictionary tsv for the discrepancy
  report.

- .db_ready:

  Ignored; declare a dependency on the metadata-DB target so targets
  runs DB population first.

## Value

Named list of per-sample dictionary tibbles.
