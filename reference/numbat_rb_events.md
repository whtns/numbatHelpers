# Canonical RB SCNAs present in a numbat consensus segmentation

An event counts only when the segments supporting it cover at least
`min_arm_frac` of the target arm. Without that floor a focal deletion of
a few Mb is indistinguishable from arm-level loss in the output, which
is not what "16q-" means in retinoblastoma. See
[`numbat_rb_arm_frac()`](https://whtns.github.io/numbatHelpers/reference/numbat_rb_arm_frac.md).

## Usage

``` r
numbat_rb_events(segs, min_arm_frac = RB_MIN_ARM_FRAC)
```

## Arguments

- segs:

  A `segs_consensus` table (data.frame/data.table) from a numbat object
  or a `segs_consensus_k.tsv` file.

- min_arm_frac:

  Minimum fraction of the target arm that supporting segments must
  cover. Defaults to `RB_MIN_ARM_FRAC` (0.15). Pass 0 to reproduce the
  old size-agnostic behaviour.

## Value

Character vector of event names, e.g. `c("1q_gain", "16q_loss")`,
carrying an `arm_frac` attribute with the coverage of all five events.
