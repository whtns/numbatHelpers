# Getting started with numbatHelpers

This vignette follows one sample from numbat output to named subclones.
The steps that need a Seurat object and numbat’s own plotting methods
are shown at the end as code to run on real data.

``` r

library(numbatHelpers)
```

## 1. Find the numbat results

numbat writes one directory per sample.
[`retrieve_numbat_rds_files()`](https://whtns.github.io/numbatHelpers/reference/retrieve_numbat_rds_files.md)
finds every `<accession>_numbat.rds` under a directory and names the
paths by accession. The package ships a small example: 60 cells from
numbat’s TNBC1 data, made into one sample, `SRX0000001`, with three
clones.

``` r

numbat_dir <- numbatHelpers_example()
nb_files <- retrieve_numbat_rds_files(numbat_dir)
nb_files
#> /home/runner/work/_temp/Library/numbatHelpers/extdata/numbat/SRX0000001/SRX0000001_numbat.rds
```

A directory with no results gives a warning rather than a silent empty
vector:

``` r

empty <- file.path(tempdir(), "no_numbat_here")
dir.create(empty, showWarnings = FALSE)
res <- retrieve_numbat_rds_files(empty)
#> Warning: No numbat results found in /tmp/Rtmpi9CABG/no_numbat_here.
#> ℹ Looked for files named '<SRR|SRX accession>_numbat.rds', searching
#>   subdirectories.
```

## 2. What did numbat call?

[`numbat_scna_table()`](https://whtns.github.io/numbatHelpers/reference/numbat_scna_table.md)
summarises the consensus segments. It gives one row per segment, with
its chromosome arm, size, state, log-likelihood ratio and the fraction
of cells whose posterior exceeds 0.5.

``` r

nb <- readRDS(nb_files[["SRX0000001"]])
head(numbat_scna_table(nb))
#>   CHROM  arm seg start_Mb end_Mb size_Mb state    LLR cell_frac n_genes n_snps
#> 1     1 1p-q  1a     0.83 248.92   248.1   del 4057.8     0.733    1068   4750
#> 2     2 2p-q  2a     0.22 242.00   241.8   del 3576.2     0.733     713   4841
#> 3     3 3p-q  3a     1.10 197.96   196.9   del 3953.3     0.733     603   4044
#> 4     4 4p-q  4b     0.37 189.99   189.6   del 1684.3        NA     381   2237
#> 5     5   5q  5b    52.95 181.26   128.3   del 3114.5     0.417     388   1565
#> 6     6 6p-q  6a     0.29 170.58   170.3   del 5707.7     0.733     423   1876
#>   arm_frac rb_event
#> 1       NA         
#> 2       NA         
#> 3       NA         
#> 4       NA         
#> 5       NA         
#> 6       NA
```

## 3. Name the subclones

numbat names clones by segment ids (`GT_opt`, e.g. `"1a,3a,16b"`).
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md)
maps readable SCNA labels to those ids:

``` r

simp <- compute_clone_simplifications(nb_files[["SRX0000001"]])
head(simp)
#> $`10q-`
#> [1] "10a"
#> 
#> $`11q-`
#> [1] "11a"
#> 
#> $`12q-`
#> [1] "12b"
#> 
#> $`13q-`
#> [1] "13a"
#> 
#> $`14q-`
#> [1] "14a"
#> 
#> $`15q-`
#> [1] "15a"
```

[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md)
applies the mapping to every clone of every sample. In a pipeline, the
mapping per sample usually comes from a curated YAML file
(`large_clone_simplifications.yaml`) rather than from the automatic one
above.

``` r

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
```

## 4. Store the labels

The labels go into one SQLite table, so plotting code can join them onto
cells at load time with
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md).
That way they never go stale inside saved Seurat objects. Here a
temporary database is used:

``` r

db <- tempfile(fileext = ".sqlite")
write_clone_labels_db(labels, yaml_md5 = "example", sqlite_path = db)
read_clone_labels("SRX0000001", sqlite_path = db)
#> # A tibble: 3 × 7
#>   sample_id  clone_opt GT_opt                 n_cells scna  yaml_md5 recorded_at
#>   <chr>          <int> <chr>                    <int> <chr> <chr>    <chr>      
#> 1 SRX0000001         1 ""                          16 ""    example  2026-12-08…
#> 2 SRX0000001         2 "1a,2a,3a,4b,5b,6a,7b…      22 "1q-… example  2026-12-08…
#> 3 SRX0000001         3 "1a,2a,3a,4b,5b,6a,7b…      22 "1q-… example  2026-12-08…
```

Reading from a database that does not exist stops with a clear message
instead of creating an empty file:

``` r

read_clone_labels(sqlite_path = file.path(tempdir(), "missing.sqlite"))
#> Error in `read_clone_labels()`:
#> ! `sqlite_path`: SQLite database not found.
#> ✖ /tmp/Rtmpi9CABG/missing.sqlite
#> ℹ Working directory: /home/runner/work/numbatHelpers/numbatHelpers/vignettes.
#>   Relative paths are read from there.
```

## 5. With real data: heatmaps, clone trees and clone differential expression

These steps need the sample’s Seurat object, and the numbat result saved
by
[`numbat::run_numbat()`](https://kharchenkolab.github.io/numbat/reference/run_numbat.html)
as an R6 object. In `external_rb_scrnaseq_proj` they are targets, one
branch per sample:

``` r

nb_files <- retrieve_numbat_rds_files("output/numbat_t1e5/")
seu_path <- "output/seurat/SRX10264523_filtered_seu.rds"
simplifications <- yaml::read_yaml("config/large_clone_simplifications.yaml")
comparisons <- yaml::read_yaml("config/large_clone_comparisons.yaml")

# numbat heatmap of the cells in the Seurat object (PDF paths)
make_numbat_heatmaps(seu_path, nb_files, p_min = 0.9)

# clone tree with SCNA-named edges (PDF path)
save_clone_tree_from_path(seu_path, nb_files, simplifications)

# differential expression between related clones, genes inside the SCNA
diffex <- find_diffex_clones(seu_path, nb_files, comparisons, location = "cis")

# ... and within each cluster, to separate state from clone effects
find_diffex_bw_clones_for_each_cluster(seu_path, nb_files, comparisons,
                                       cluster_dictionary = read_cluster_dictionary(),
                                       location = "cis")
```

When a sample has nothing to do, for example no numbat run, these
functions return `NA` or an empty list with a warning. One sample cannot
stop the pipeline. When an input file is missing, they stop with a
message naming the file and the working directory.

## Where next

- [`?numbatHelpers`](https://whtns.github.io/numbatHelpers/reference/numbatHelpers-package.md)
  lists the main functions for each step.
- The reference index groups every function by family.
- Deprecated functions say what replaces them.
