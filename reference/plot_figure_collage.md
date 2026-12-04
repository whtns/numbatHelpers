# Assemble a per-sample figure collage (heatmap + CC scatter + clone tree + distribution)

Assemble a per-sample figure collage (heatmap + CC scatter + clone
tree + distribution)

## Usage

``` r
plot_figure_collage(
  seu_path = NULL,
  cluster_order = NULL,
  nb_paths = NULL,
  clone_simplifications = NULL,
  group.by = "SCT_snn_res.0.6",
  assay = "SCT",
  height = 10,
  width = 18,
  equalize_scna_clones = FALSE,
  phase_levels = c("pm", "g1", "g1_s", "s", "s_g2", "g2", "g2_m", "hsp", "hypoxia",
    "other", "s_star"),
  kept_phases = NULL,
  rb_scna_samples,
  large_clone_comparisons,
  scna_of_interest = "1q",
  min_cells_per_cluster = 50,
  return_plots = FALSE,
  split_columns = "clusters"
)
```

## Arguments

- seu_path:

  File path to filtered Seurat object RDS

- cluster_order:

  Named list of cluster order data frames

- nb_paths:

  Named character vector of numbat RDS paths

- clone_simplifications:

  Clone simplification mappings

- group.by:

  Seurat metadata column for clustering (default: "SCT_snn_res.0.6")

- assay:

  Seurat assay (default: "SCT")

- height:

  PDF height in inches

- width:

  PDF width in inches

- equalize_scna_clones:

  Downsample clones to equal size

- phase_levels:

  Ordered vector of phase level labels

- kept_phases:

  Subset of phase_levels to retain

- rb_scna_samples:

  Samples with RB SCNA

- large_clone_comparisons:

  Named list of clone comparison specs

- scna_of_interest:

  SCNA arm label (default: "1q")

- min_cells_per_cluster:

  Minimum cells required per cluster

- return_plots:

  Return plot objects instead of saving

- split_columns:

  Metadata column to split heatmap columns

## Value

File path of output PDF
