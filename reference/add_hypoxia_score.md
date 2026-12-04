# Subset Seurat object to high-hypoxia cells and save

Read a hypoxia-seurat RDS file, subset to cells with
`hypoxia_score > threshold`, run clustering, and save the resulting
Seurat object to disk.

## Usage

``` r
add_hypoxia_score(seu)
```

## Arguments

- seu:

  A Seurat object.

## Value

Path to the saved high-hypoxia Seurat RDS file.
