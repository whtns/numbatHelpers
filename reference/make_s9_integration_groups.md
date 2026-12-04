# Integration groups of S9 pairs

Two kinds, one pair per tumor in each:

- `page_<slug>`: an S9 page with at least `min_tumors` tumors;

- `alone_<scna>`: every pair that acquires that RB SCNA without another
  RB SCNA, whatever the background. A tumor with several pairs in a
  group keeps the one with adjusted == FALSE, then the later iteration.
  `expect_iteration` asserts that choice for named samples.

## Usage

``` r
make_s9_integration_groups(
  pairs,
  min_tumors = 2,
  min_cells = 20,
  expect_iteration = c(SRX11133592 = 2L)
)
```

## Arguments

- pairs:

  Output of read_s9_pairs()

- min_tumors:

  Minimum tumors per group

- min_cells:

  Minimum filtered cells per clone (pages csv
  n_with_filt/n_without_filt)

- expect_iteration:

  Named integer: sample -\> iteration it must resolve to

## Value

Pair rows with group_id, group_label, group_kind
