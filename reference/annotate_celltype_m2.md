# Per-cell M2 cell-type call and cell-type exclusion

Correlates each cell's log1p(CP10k) expression with the log1p(CP10k)
plae pseudobulk (all 30 types) over the object's variable features and
takes the best-correlated type. With `calib`, also computes calibrated
marker support and `celltype_exclude` = the call's group is in
[`celltype_m2_excluded_groups()`](https://whtns.github.io/numbatHelpers/reference/celltype_m2_excluded_groups.md)
AND (one of its panels
([`celltype_group_panels()`](https://whtns.github.io/numbatHelpers/reference/celltype_group_panels.md))
is positive OR the group makes up at least `majority` of the cell's
`cluster` OR at least `cluster_panel_rate` of the cell's cluster in any
of `marker_clusters` (clusters of at least `min_cluster_size` cells) is
positive for the group's panels OR `p_cnv` \< `diploid_p`).
`celltype_support` records the first source that applies: marker,
cluster_majority, cluster_markers, diploid_genotype or none.

## Usage

``` r
annotate_celltype_m2(
  seu,
  calib = NULL,
  ref_path = "/project2/cobrinik_1090/Homo_sapiens/numbat/plae_ref.rds",
  assay = "gene",
  genes = NULL,
  chunk = 2000L,
  cluster = "gene_snn_res.0.2",
  majority = 0.6,
  marker_clusters = c("gene_snn_res.0.2", "gene_snn_res.0.4", "gene_snn_res.0.6"),
  cluster_panel_rate = 0.2,
  min_cluster_size = 20L,
  p_cnv = NULL,
  diploid_p = 0.1,
  is_tumor = NULL,
  neighbor_k = 20L,
  neighbor_share = 0.5,
  neighbor_tumor_p = 0.5,
  protect_tumor_p = 0.5,
  reduction = "pca",
  dims = 1:30
)

celltype_m2_calls(
  seu,
  ref_path = "/project2/cobrinik_1090/Homo_sapiens/numbat/plae_ref.rds",
  assay = "gene",
  genes = NULL,
  chunk = 2000L,
  lognorm = NULL
)
```

## Arguments

- seu:

  Seurat object.

- calib:

  Optional logical vector over cells (confident tumor cells) for marker
  calibration. NULL: no marker columns and `celltype_exclude` is FALSE
  everywhere.

- ref_path:

  Path to the plae pseudobulk (genes x cell types, counts).

- assay:

  Assay whose counts are used (default "gene").

- genes:

  Optional gene set; default the object's variable features.

- chunk:

  Cells per correlation chunk.

- cluster:

  Metadata column with clusters for the majority support (NULL: markers
  only).

- majority:

  Minimum share of the cluster in the call's group for majority support.

- marker_clusters:

  Metadata columns (resolutions) for cluster-marker support; missing
  columns are skipped.

- cluster_panel_rate:

  Minimum share of a cluster positive for the group's panels.

- min_cluster_size:

  Minimum cluster size for cluster-marker support.

- p_cnv:

  Optional numeric vector over cells (numbat posterior of being tumor);
  NULL or NA: no genotype support.

- diploid_p:

  A cell with `p_cnv` below this counts as confidently diploid.

- is_tumor:

  Optional logical vector over cells (numbat genotype present); TRUE
  cells never get neighborhood support.

- neighbor_k:

  Neighbors per cell for neighborhood support.

- neighbor_share:

  Minimum share of neighbors that are excluded cells of one group; NULL
  turns neighborhood support off.

- neighbor_tumor_p:

  Cells with `p_cnv` above this never get neighborhood support.

- protect_tumor_p:

  Cells with `p_cnv` above this are never excluded (NULL: no guard).

- reduction, dims:

  Embedding used for the neighbors (missing reduction: support skipped).

- lognorm:

  Optional precomputed `.lognorm_counts()` result.

## Value

`seu` with metadata `celltype_m2`, `celltype_m2_r`,
`celltype_m2_margin`, `celltype_m2_group`, `celltype_m2_cluster_share`,
`celltype_m2_cluster_panel_rate`, `celltype_pos_<panel>`,
`celltype_neighbor_group`, `celltype_neighbor_share`, `celltype_support`
and `celltype_exclude`.

For `celltype_m2_calls()`, a data.frame with `celltype_m2`,
`celltype_m2_r`, `celltype_m2_margin` and `celltype_m2_group`, rownames
= cells.

## Details

Tumor guard (2026-12-02): a cell numbat calls CNV-positive (`p_cnv` \>
`protect_tumor_p`) is never excluded, whatever its support;
`celltype_support` is "tumor_protected" for these. Cells without a
`p_cnv` (no numbat genotype) can still be excluded. The cutoff is
`p_cnv`, not clone membership: numbat sometimes puts normal rods and
Muller glia in a one-event clone with `p_cnv` near 0
(docs/celltype_removed_tumor_audit.md).

Neighborhood support: a cell that is not excluded by the rule above (any
M2 call) is also excluded when at least `neighbor_share` of its
`neighbor_k` nearest neighbors in `reduction` space are excluded cells
of one group, unless it is CNV+ (`is_tumor` TRUE or `p_cnv` \>
`neighbor_tumor_p`). Single pass: these cells do not seed further
exclusions. `celltype_support` is "neighborhood" for them;
`celltype_neighbor_group` / `celltype_neighbor_share` record the
dominant excluded group among every cell's neighbors.
