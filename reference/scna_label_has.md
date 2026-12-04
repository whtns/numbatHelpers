# Test subclone labels for an arm-level SCNA

Subclone labels (the `scna` column, built from
`config/large_clone_simplifications.yaml`) are space-joined event names
such as "16q- 1q+". Plain substring matching misfires once every segment
is labelled: "12p-" contains "2p" and "16pcnloh" contains "6p", while
the whole-chromosome gain "2+" does not contain "2p". This matches the
chromosome number only when it is not preceded by another digit, and
counts a whole-chromosome event of the same sign ("1+", "16-") as the
arm event. Focal labels ("6 p+ focal") never match.

## Usage

``` r
scna_label_has(labels, scna)
```

## Arguments

- labels:

  character vector of subclone labels

- scna:

  arm event: "1q", "2p", or with a sign, "1q+", "16q-"

## Value

logical vector, FALSE for NA labels
