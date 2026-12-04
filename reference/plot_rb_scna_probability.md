# Per-cell SCNA probability at the canonical RB events of one sample

Probability on y, cells on x, one facet per supporting segment, coloured
by CNV state with the clone assignment as a ribbon beneath – the same
figure
[`plot_variability_at_SCNA()`](https://whtns.github.io/numbatHelpers/reference/plot_variability_at_SCNA.md)
produces, but sourced from the numbat object alone and restricted to the
canonical RB segments.

## Usage

``` r
plot_rb_scna_probability(
  nb,
  sample_id = NULL,
  min_arm_frac = RB_MIN_ARM_FRAC,
  p_min = 0.9
)
```

## Arguments

- nb:

  A numbat object (R6 `Numbat`).

- sample_id:

  Label for the title; taken from `nb$label` when NULL.

- min_arm_frac:

  Arm-coverage floor passed to
  [`numbat_rb_segments()`](https://whtns.github.io/numbatHelpers/reference/numbat_rb_segments.md).

- p_min:

  Where to draw the reference line.

## Value

A ggplot, or NULL when the object carries no canonical event above the
floor or the heatmap panel cannot be built.
