# numbat's rolling-expression panel with a sequencing-depth bar

A fork of `numbat:::plot_exp_roll()`, which takes no annotation
argument. Two changes beyond the bar itself:

## Usage

``` r
plot_exp_roll_annotated(
  gexp_roll_wide,
  hc,
  k,
  gtf,
  lim = 0.8,
  n_sample = 300,
  annot = NULL,
  seed = 1L,
  plot_tree = TRUE,
  annot_width = 0.45
)
```

## Arguments

- gexp_roll_wide:

  Cells x genes rolling-mean expression matrix.

- hc:

  Hierarchical clustering of cells (`nb$hc`).

- k:

  Number of clusters to cut `hc` into.

- gtf:

  Gene position table (`nb$gtf`).

- lim:

  Colour scale limit, passed through to the fill scale.

- n_sample:

  Number of cells to draw.

- annot:

  Optional data frame with `cell` and `depth` columns; when NULL the
  function reproduces numbat's own panel (seeded).

- seed:

  Integer seed for the cell draw.

- plot_tree:

  Whether to prepend the dendrogram.

- annot_width:

  Relative width of the depth bar.

## Value

A patchwork object.

## Details

- **The cell sample is seeded.** numbat draws `n_sample` cells with an
  unseeded [`sample()`](https://rdrr.io/r/base/sample.html), so the
  panel differs on every rebuild and no bar could be aligned to it. That
  also means the current panel is not reproducible run to run,
  independently of this annotation.

- **The bar shares the heatmap's row faceting.**
  `facet_grid(cluster ~ .)` with `space = "free"` gives both panels row
  heights proportional to the same cell counts, which is what keeps them
  aligned.
