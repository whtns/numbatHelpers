# Tidy the segments a numbat object called, with arms and cell fractions

Tidy the segments a numbat object called, with arms and cell fractions

## Usage

``` r
numbat_scna_table(nb, non_neutral_only = TRUE)
```

## Arguments

- nb:

  A numbat object (R6 `Numbat` or the recovered-list fallback).

- non_neutral_only:

  Drop `neu` segments.

## Value

data.frame with one row per consensus segment: arm, Mb coordinates,
state, LLR, and `cell_frac` (fraction of cells with posterior p_cnv \>
0.5). `NULL` if `nb` has no `segs_consensus`.

## See also

Other clone labels and SCNA tables:
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md),
[`build_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/build_clone_labels.md),
[`compute_clone_simplifications()`](https://whtns.github.io/numbatHelpers/reference/compute_clone_simplifications.md),
[`read_clone_labels()`](https://whtns.github.io/numbatHelpers/reference/read_clone_labels.md),
[`simplify_gt()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt.md),
[`simplify_gt_col()`](https://whtns.github.io/numbatHelpers/reference/simplify_gt_col.md),
[`subset_to_1q()`](https://whtns.github.io/numbatHelpers/reference/subset_to_1q.md),
[`write_clone_labels_db()`](https://whtns.github.io/numbatHelpers/reference/write_clone_labels_db.md)

## Examples

``` r
nb <- readRDS(numbatHelpers_example("SRX0000001/SRX0000001_numbat.rds"))
numbat_scna_table(nb)
#>    CHROM   arm seg start_Mb end_Mb size_Mb state    LLR cell_frac n_genes
#> 1      1  1p-q  1a     0.83 248.92   248.1   del 4057.8     0.733    1068
#> 2      2  2p-q  2a     0.22 242.00   241.8   del 3576.2     0.733     713
#> 3      3  3p-q  3a     1.10 197.96   196.9   del 3953.3     0.733     603
#> 4      4  4p-q  4b     0.37 189.99   189.6   del 1684.3        NA     381
#> 5      5    5q  5b    52.95 181.26   128.3   del 3114.5     0.417     388
#> 6      6  6p-q  6a     0.29 170.58   170.3   del 5707.7     0.733     423
#> 7      7    7p  7b    33.75  47.96    14.2   del 1058.6     0.783      40
#> 8      8  8p-q  8a     0.43 145.05   144.6   del 1350.0     0.733     358
#> 9      9  9p-q  9a     0.01 137.83   137.8   del 1854.6     0.733     424
#> 10    10 10p-q 10a     0.17 133.42   133.2   del 9201.2     0.733     398
#> 11    11 11p-q 11a     0.21 134.25   134.0   del 6423.5     0.750     596
#> 12    12 12p-q 12b     0.38 133.14   132.8   del 1866.9        NA     583
#> 13    13   13q 13a    19.63 114.32    94.7   del  925.3     0.717     190
#> 14    14   14q 14a    20.28 105.84    85.6   del 1504.2     0.733     352
#> 15    15   15q 15a    22.79 101.63    78.8   del 4816.8     0.650     314
#> 16    16 16p-q 16b     0.05  90.02    90.0   del 3300.6        NA     451
#> 17    17 17p-q 17a     0.24  83.08    82.8   del 4910.4     0.733     609
#> 18    18 18p-q 18a     0.17  80.23    80.1   del 2068.7     0.683     143
#> 19    19   19p 19a     0.28  23.22    22.9   del 1564.7     0.417     327
#> 20    20 20p-q 20a     0.28  64.26    64.0   del 1217.9     0.750     277
#> 21    21   21q 21a    13.84  46.64    32.8   del  492.6     0.700     101
#> 22    22   22q 22a    16.65  50.77    34.1   del  805.7     0.750     257
#>    n_snps arm_frac rb_event
#> 1    4750       NA         
#> 2    4841       NA         
#> 3    4044       NA         
#> 4    2237       NA         
#> 5    1565       NA         
#> 6    1876       NA         
#> 7      97       NA         
#> 8    1929       NA         
#> 9    2102       NA         
#> 10   1762       NA         
#> 11   1493       NA         
#> 12   2884       NA         
#> 13   1391    0.979     13q-
#> 14   1896       NA         
#> 15   1239       NA         
#> 16   1134    0.995     16q-
#> 17   1509       NA         
#> 18    737       NA         
#> 19    557       NA         
#> 20   1443       NA         
#> 21    574       NA         
#> 22   1042       NA         
```
