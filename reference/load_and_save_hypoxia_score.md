# Score hypoxia and save

Reads a Seurat object, adds cell-cycle scores if missing and a hypoxia
module score, and saves it as `<prefix>_seu_hypoxia.rds`.

## Usage

``` r
load_and_save_hypoxia_score(seu_path)
```

## Arguments

- seu_path:

  Path to a Seurat object saved as `.rds` (typically
  `*_filtered_seu.rds`).

## Value

The output path, or `NA_character_` for an `NA` input.

## See also

Other hypoxia:
[`merge_hypoxia_with_diploid()`](https://whtns.github.io/numbatHelpers/reference/merge_hypoxia_with_diploid.md),
[`subset_seu_by_expression()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_expression.md)
