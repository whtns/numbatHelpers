# Ensure a Seurat object carries `hypoxia_score` and a `mito_score`

The SCNA collages annotate their heatmap columns with the per-cell
hypoxia and mitochondrial scores.
[`add_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/add_hypoxia_score.md)
is what produces them in the pipeline, but only the hypoxia-split
objects have been through it – the `*_filtered_seu.rds` set the FILTERED
collages are built from predates that step, so the columns have to be
computed here.

## Usage

``` r
.ensure_hypoxia_scores(
  seu,
  cache_path = NULL,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- seu:

  A Seurat object.

- cache_path:

  Path to the `.rds` `seu` was read from; the cache key. `NULL` disables
  caching (always recompute, never write).

- sqlite_path:

  Path to the metadata SQLite database.

## Value

`seu` with `hypoxia_score` and `mito_score` present, or unchanged if
scoring fails – the caller then simply omits those annotations.

## Details

Also derives `mito_score`, the mitochondrial module score in its natural
orientation.
[`add_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/add_hypoxia_score.md)
stores `MT` already multiplied by -1 (so that averaging it with
`hypoxia` gives the composite `hypoxia_score`); annotating with `MT`
directly would read backwards – pale where mitochondrial content is
highest.

Computed ONCE PER SAMPLE, on the whole object, and cached in the
`cell_scores` table of `batch_hashes.sqlite` (keyed on the source
`.rds`, alongside the other per-cell numerics in `cell_qc_values`). Two
reasons:

- `hypoxia_score` is rescaled to \[0, 1\] over whatever cells it is
  computed on. Scoring a two-clone subset would put its 0 and 1 at the
  subset's extremes, so no two panels – and neither of the two-clone /
  all-clone views of the same sample – would share a scale. Score the
  full object, then subset.

- The same `*_filtered_seu.rds` feeds the two-clone and all-clone
  builders once per SCNA of interest, so an uncached score would be
  recomputed four or more times per sample:
  [`add_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/add_hypoxia_score.md)
  pulls all of MSigDB and runs
  [`Seurat::AddModuleScore()`](https://satijalab.org/seurat/reference/AddModuleScore.html)
  on every cell each time.

The cache is reused only when it covers every cell of the object handed
in (see
[`read_cell_scores_from_db()`](https://whtns.github.io/numbatHelpers/reference/read_cell_scores_from_db.md)),
so a differently-filtered object rescores rather than silently
inheriting another subset's rescaled values.
