# Name a per-sample diffex list, erroring clearly on a length mismatch

The oncoprint builders name their cis/trans/all diffex lists from a
vector of sample ids (`names(x) <- ids`). Base R recycles or errors
cryptically when the lengths disagree
(`'names' attribute [34] must be the same length as the vector [33]`),
and – worse – a same-length-but-wrong vector silently mislabels every
sample. The list must be named from the SAME target it maps over (the
low-hypoxia sample ids), one id per branch, in branch order.

## Usage

``` r
.name_by_sample(x, ids, what = "diffex list")
```

## Arguments

- x:

  A per-branch list (one element per low-hypoxia sample).

- ids:

  Character vector of sample ids, one per element of `x`.

- what:

  Label for the error message.

## Value

`x` with `names(x) <- ids`.
