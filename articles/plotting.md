# Plotting numbat results

This vignette shows the plots you can draw from a numbat result alone.
It uses the bundled example, which has 60 cells and three clones (see
[`?numbatHelpers_example`](https://whtns.github.io/numbatHelpers/reference/numbatHelpers_example.md)).
Plots that need a Seurat object or numbat’s own R6 methods are covered
at the end.

``` r

library(numbatHelpers)
library(ggplot2)

nb_file <- numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds")
nb <- readRDS(nb_file)
```

## Where are the SCNAs?

[`plot_numbat_scna_map()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_scna_map.md)
draws one panel per chromosome on a real Mb scale. Called segments are
coloured by CNV state and labelled with their arm, LLR and the fraction
of cells that carry them. The five canonical retinoblastoma windows
(1q+, 2p+, 6p+, 13q-, 16q-) are shaded. Chromosomes 1, 2, 6, 13 and 16
always appear, so you can see that an RB event is absent as well as
present.

``` r

plot_numbat_scna_map(nb, title = "SRX0000001")
```

![](plotting_files/figure-html/scna-map-1.png)

## The called segments as a table

[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md)
returns the same segments as a data frame.
[`plot_numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/plot_numbat_scna_table.md)
draws that table as a graphic, so it can go on a PDF page next to the
map. Here it is cut down to the RB chromosomes so it fits the page. The
`arm_frac` and `rb_event` columns show which segments count as canonical
RB events:

``` r

scna <- numbat_scna_table(nb)
scna_rb <- scna[scna$CHROM %in% c("1", "2", "6", "13", "16"), ]

grid::grid.newpage()
grid::grid.draw(plot_numbat_scna_table(scna_rb, title = "SRX0000001, RB chromosomes"))
```

![](plotting_files/figure-html/scna-table-1.png)

## How confident is each cell?

[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md)
plots each cell’s posterior probability of the SCNA (`p_cnv`), with one
facet per segment and a strip underneath showing each cell’s clone. If a
segment’s posteriors pile up at 0 and 1, the clones are cleanly
separated on it. A cloud near 0.5 means the call is uncertain.

The function takes numbat’s per-cell table (`joint_post`) with each
cell’s clone joined on and a `cell_index` for the x axis. Here cells are
ordered by clone, then by their mean posterior. Six segments are shown:
the RB chromosomes, plus 7b and 21a, whose calls are less certain:

``` r

cp <- nb$clone_post[order(nb$clone_post$clone_opt, nb$clone_post$p_cnv), ]
d <- merge(nb$joint_post, cp[, c("cell", "clone_opt")], by = "cell")
d$cell_index <- match(d$cell, cp$cell)
d <- d[d$seg %in% c("1a", "2a", "6a", "13a", "16a", "7b", "21a"), ]

plot_variability_at_SCNA(d, p_min = 0.9)
```

![](plotting_files/figure-html/variability-1.png)

On segments shared by every tumour clone (1a, 2a, 6a), clones 2 and 3
sit at 1 and the diploid clone 1 sits at 0. On 7b and 21a some cells
fall in between.

## Clone sizes, with SCNA names

numbat names clones by segment ids.
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md)
and
[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md)
turn those ids into readable SCNA labels (see
[`vignette("getting-started")`](https://whtns.github.io/numbatHelpers/articles/getting-started.md)).
The label table also counts the cells in each clone, which is enough for
a quick bar chart:

``` r

nb_files <- retrieve_numbat_rds_files(numbatHelpers_example())
simp <- compute_clone_simplifications(nb_files[["SRX0000001"]])
labels <- build_clone_labels(nb_files, list(SRX0000001 = simp))
labels
#>    sample_id clone_opt
#> 1 SRX0000001         1
#> 2 SRX0000001         2
#> 3 SRX0000001         3
#>                                                                           GT_opt
#> 1                                                                               
#> 2     1a,2a,3a,4b,5b,6a,7b,8a,9a,10a,11a,12b,13a,14a,15a,17a,18a,19a,20a,21a,22a
#> 3 1a,2a,3a,4b,5b,6a,7b,8a,9a,10a,11a,12b,13a,14a,15a,16b,17a,18a,19a,20a,21a,22a
#>   n_cells
#> 1      16
#> 2      22
#> 3      22
#>                                                                                                   scna
#> 1                                                                                                     
#> 2      1q- 2q- 3q- 4q- 5q- 6q- 7p- 8q- 9q- 10q- 11q- 12q- 13q- 14q- 15q- 17q- 18q- 19p- 20q- 21q- 22q-
#> 3 1q- 2q- 3q- 4q- 5q- 6q- 7p- 8q- 9q- 10q- 11q- 12q- 13q- 14q- 15q- 16q- 17q- 18q- 19p- 20q- 21q- 22q-

labels$label <- sprintf("clone %d: %s", labels$clone_opt,
                        ifelse(nzchar(labels$scna), labels$scna, "diploid"))
labels$label <- stringr::str_wrap(labels$label, width = 40)

ggplot(labels, aes(x = n_cells, y = reorder(label, -clone_opt))) +
  geom_col(fill = "gray40", width = 0.6) +
  geom_text(aes(label = n_cells), hjust = -0.3, size = 3.5) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "cells", y = NULL) +
  theme_minimal()
```

![](plotting_files/figure-html/clone-sizes-1.png)

## With real data

These functions draw from a full numbat run (the R6 object saved by
[`numbat::run_numbat()`](https://kharchenkolab.github.io/numbat/reference/run_numbat.html))
and, for most of them, the sample’s Seurat object. Each one writes files
and returns their paths, so they fit into a targets pipeline:

``` r

nb_files <- retrieve_numbat_rds_files("output/numbat_t1e5/")
seu_path <- "output/seurat/SRX10264523_filtered_seu.rds"
simplifications <- yaml::read_yaml("config/large_clone_simplifications.yaml")

# numbat's phylo heatmap, restricted to the cells in the Seurat object (PDF paths)
make_numbat_heatmaps(seu_path, nb_files, p_min = 0.9)

# clone tree with edges named by SCNA (PDF path)
save_clone_tree_from_path(seu_path, nb_files, simplifications)

# per-cell posterior at the canonical RB events only. This needs the R6 object,
# because it calls nb$plot_phylo_heatmap()
nb <- readRDS(nb_files[["SRX10264523"]])
plot_rb_scna_probability(nb, sample_id = "SRX10264523")

# karyograms of the high-confidence SCNAs (writes to results/karyograms/)
make_rb_scna_ideograms_multi(nb_files[["SRX10264523"]])

# three-page QC PDF: SCNA map, segment table and phylo heatmap
qc_numbat_rds(nb_files[["SRX10264523"]], out_dir = "results/numbat_round_qc")
```
