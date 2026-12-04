# Select 1q clone Seurat objects and save

Wrapper that subsets the provided Seurat object to 1q clones, saves the
resulting Seurat RDS and creates a clone distribution figure.

## Usage

``` r
subset_to_16q(seu, file_id = NULL, slug = "", ...)
```

## Arguments

- seu:

  A Seurat object.

- file_id:

  File name used to look up the cluster order.

- slug:

  Optional slug appended to output filenames.

- ...:

  Additional arguments passed to downstream plotting functions.

## Value

Path to the generated PDF clone distribution figure.
