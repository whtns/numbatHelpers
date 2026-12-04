# Segments supporting each canonical RB event

Segments supporting each canonical RB event

## Usage

``` r
numbat_rb_segments(segs, min_arm_frac = RB_MIN_ARM_FRAC)
```

## Arguments

- segs:

  A `segs_consensus` table.

- min_arm_frac:

  Arm-coverage floor; events below it are not returned.

## Value

data.frame of `seg`, `CHROM` and the `event` each supports. Empty if the
sample carries no canonical event above the floor.
