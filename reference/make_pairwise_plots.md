# Create a plot visualization

Create a plot visualization

## Usage

``` r
make_pairwise_plots(
  clone_set,
  clone_comparison,
  seu,
  sample_id,
  var_y = "clusters"
)
```

## Arguments

- clone_set:

  Parameter for clone set

- clone_comparison:

  Parameter for clone comparison

- seu:

  Seurat object

- sample_id:

  Parameter for sample id

- var_y:

  Character string (default: "clusters")

## Value

ggplot2 plot object
