# Collate per-sample hypoxia partition summary

Assembles a three-column PDF (subset \| low hypoxia \| high hypoxia) for
one sample, with the hypoxia score distribution plot as a header row.

## Usage

``` r
collate_hypoxia_summary(
  seu_path,
  score_plot_file,
  subset_heatmap_file,
  low_heatmap_file,
  high_heatmap_file,
  density = 300
)
```

## Arguments

- seu_path:

  Path to the hypoxia-scored Seurat RDS (used to derive sample_id).

- score_plot_file:

  PDF produced by plot_hypoxia_score() for this sample.

- subset_heatmap_file:

  Marker heatmap PDF for the full hypoxia-scored seu.

- low_heatmap_file:

  Marker heatmap PDF for the low-hypoxia subset.

- high_heatmap_file:

  Marker heatmap PDF for the high-hypoxia subset.

- density:

  Integer rasterisation DPI passed to magick (default 300).

## Value

Path to the written summary PDF, or NULL if no panels were found.
