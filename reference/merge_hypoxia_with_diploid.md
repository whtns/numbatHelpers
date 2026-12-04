# Merge a low-hypoxia object with the diploid reference

Converts both to v3 assays, removes shared cells from the diploid
object, merges and saves.

## Usage

``` r
merge_hypoxia_with_diploid(hypoxia_seu_path, diploid_seu_path, slug)
```

## Arguments

- hypoxia_seu_path:

  Path to the hypoxia-subset Seurat object.

- diploid_seu_path:

  Path to the diploid reference object (see
  [`assemble_diploid_seu()`](https://whtns.github.io/numbatHelpers/reference/assemble_diploid_seu.md)).

- slug:

  Short tag added to output file names.

## Value

The output path.

## See also

Other hypoxia:
[`load_and_save_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/load_and_save_hypoxia_score.md),
[`subset_seu_by_expression()`](https://whtns.github.io/numbatHelpers/reference/subset_seu_by_expression.md)
