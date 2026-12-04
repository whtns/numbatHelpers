# Assign cells to the two clones of an S9 pair

Assign cells to the two clones of an S9 pair

## Usage

``` r
s9_cell_groups(cells, clone_post, with, without)
```

## Arguments

- cells:

  Cell barcodes (colnames of the filtered object)

- clone_post:

  clone_post\_.tsv of the pair's iteration

- with, without:

  Clone numbers

## Value

Character vector along `cells`: "with", "without" or NA
