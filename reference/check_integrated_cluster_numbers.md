# Select 16q clone Seurat objects and save

Wrapper that subsets the provided Seurat object to 16q clones, saves the
resulting Seurat RDS and creates a clone distribution figure.

## Usage

``` r
check_integrated_cluster_numbers(seu_path)
```

## Arguments

- seu_path:

  Path to an integrated Seurat `.rds`.

## Value

Path to the generated PDF clone distribution figure.
