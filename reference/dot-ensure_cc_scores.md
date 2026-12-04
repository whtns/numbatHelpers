# Ensure a Seurat object carries S.Score / G2M.Score

Adds Tirosh cell-cycle scores via
[`Seurat::CellCycleScoring()`](https://satijalab.org/seurat/reference/CellCycleScoring.html)
when they are absent, scoring on the full-gene assay ("gene"/"RNA") –
the SCT assay has too few distinct mean-expression values and errors
"Insufficient data values to produce N bins". Restores the original
default assay. Falls back to 0/"G1" only if scoring fails outright.
Mirrors the guarded block in
[`load_and_save_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/load_and_save_hypoxia_score.md).

## Usage

``` r
.ensure_cc_scores(seu)
```

## Arguments

- seu:

  A Seurat object.

## Value

`seu` with `S.Score`, `G2M.Score`, `Phase` present.
