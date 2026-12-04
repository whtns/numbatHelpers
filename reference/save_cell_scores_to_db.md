# Save per-cell module scores for a Seurat object to the database

Caches the hypoxia / mitochondrial module scores produced by
[`add_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/add_hypoxia_score.md)
in the `cell_scores` table, keyed on the RDS the scores were computed
from. Scoring pulls all of MSigDB and runs
[`Seurat::AddModuleScore()`](https://satijalab.org/seurat/reference/AddModuleScore.html)
over every cell, and the same object is scored once per SCNA of interest
by each collage builder – so without this the identical numbers are
recomputed four or more times per sample.

## Usage

``` r
save_cell_scores_to_db(
  filepath,
  sample_id,
  scores,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- filepath:

  Path to the Seurat RDS the scores were computed from (key).

- sample_id:

  Sample identifier.

- scores:

  A data.frame of per-cell scores with cells as row names and columns
  `hypoxia`, `MT`, `hypoxia_score`.

- sqlite_path:

  Path to the SQLite database.

## Value

Invisibly returns filepath.

## Details

Only whole-object scores belong here. `hypoxia_score` is rescaled to
\[0, 1\] over the cells it was computed on, so a row set written from a
subset would hand later readers of the same `filepath` a scale that is
not theirs; the readers guard against that by requiring the cached rows
to cover every cell they ask about.
