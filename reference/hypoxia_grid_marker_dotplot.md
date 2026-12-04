# Top-marker dotplot for one Seurat (sub)object at a given grouping.

Computes markers with find_all_markers() (presto), takes the top genes
per cluster, and draws a Seurat DotPlot. Title is annotated with the
cell count. Returns a placeholder panel (never errors) when markers
can't be produced.

## Usage

``` r
hypoxia_grid_marker_dotplot(sub, grp, title, n_top = 5, max_cells = 50000L)
```

## Arguments

- sub:

  Seurat object of the cells in one grid cell.

- grp:

  Metadata column grouping the cells.

- title:

  Panel title.

- n_top:

  Marker genes shown per group.

- max_cells:

  Above this many cells a placeholder panel is drawn instead.
