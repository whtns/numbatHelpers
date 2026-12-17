# Control null of meta Z: draws of the same number of control tumors

For each row of `m` (trans), the meta Z of `n_tumors` control tumors
drawn with replacement (one random control comparison per drawn tumor),
`n_null` draws. p_null = share at least as extreme in the same
direction; null_q95 = 95th percentile of \|null Z\|.

## Usage

``` r
pw_null_p(m, cz, n_null = 2000, seed = 1)
```

## Arguments

- m:

  Meta rows: location, phase_level, pathway, n_tumors, Z

- cz:

  Control z per comparison: key, tumor, phase_level, pathway, z
  (pw_stouffer() by key)

- n_null:

  Draws

- seed:

  Seed

## Value

`m` with p_null and null_q95
