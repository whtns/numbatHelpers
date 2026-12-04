# Subset Seurat object to low-hypoxia cells and save

Read a hypoxia-seurat RDS file, subset to cells with
`hypoxia_score < threshold`, run clustering, and save the resulting
Seurat object to disk.

## Usage

``` r
subset_to_high_hypoxia(seu_path, threshold = 0.5, slug = "", ...)
```

## Arguments

- seu_path:

  Path to a Seurat RDS file containing `hypoxia_score`.

- threshold:

  Numeric threshold for low hypoxia (default 0.5).

- slug:

  Optional slug appended to output filenames.

- ...:

  Additional arguments passed to downstream clustering/assignment
  functions.

## Value

Path to the saved low-hypoxia Seurat RDS file.
