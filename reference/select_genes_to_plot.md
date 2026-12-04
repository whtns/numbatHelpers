# Create a plot visualization

Create a plot visualization

## Usage

``` r
select_genes_to_plot(
  seu,
  direction,
  mygenes,
  max_genes = 15,
  scna_of_interest = "02_p",
  in_scna = TRUE,
  only_scna = FALSE
)
```

## Arguments

- seu:

  Seurat object

- direction:

  Parameter for direction

- mygenes:

  Gene names or identifiers

- max_genes:

  Gene names or identifiers

- scna_of_interest:

  Character string (default: "02_p")

- in_scna:

  Logical flag (default: TRUE)

- only_scna:

  Logical flag (default: FALSE)

## Value

ggplot2 plot object
