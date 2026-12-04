# Compute and save hypoxia score for a Seurat RDS file

Given the path to a Seurat RDS file, compute the hypoxia score by
calling
[`add_hypoxia_score()`](https://whtns.github.io/numbatHelpers/reference/add_hypoxia_score.md)
and save the modified Seurat object to a new RDS. If the target hypoxia
RDS already exists the function returns early and does not re-compute.

## Usage

``` r
subset_to_low_hypoxia(seu_path, threshold = 0.5, slug = "", ...)
```

## Arguments

- seu_path:

  Path to an existing Seurat RDS file (e.g. "SRXxxxxx_seu.rds").

- threshold:

  Cells with `hypoxia_score` below this are kept.

- slug:

  Tag added to the output file name.

- ...:

  Unused.

## Value

Path to the hypoxia RDS file that was written (or existing file path if
skipped).
