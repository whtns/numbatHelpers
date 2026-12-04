# Segments that differ between the two clones of an S9 pair, with arm-level labels

Port of differing_segments() in src/fig_s9_clone_diffex.R.

## Usage

``` r
s9_differing_segments(clone_post, joint_post, with, without)
```

## Arguments

- clone_post, joint_post:

  numbat files of the pair's iteration

- with, without:

  Clone numbers

## Value

tibble seg, CHROM, seg_start, seg_end, cnv_state, label ("1q+", "7+"),
rb
