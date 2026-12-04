# Write the cell-state labels of one paper integration to sqlite

Write the cell-state labels of one paper integration to sqlite

## Usage

``` r
set_paper_cluster_order(
  ...,
  scna,
  resolution,
  sqlite_path = "batch_hashes.sqlite"
)
```

## Arguments

- ...:

  One argument per state, clusters joined by "\_" in display order, e.g.
  `g1 = "0_7_6", pm = "4", other = "8_10"`. Names must be in the state
  vocabulary.

- scna:

  "1q", "2p", "6p" or "16q"

- resolution:

  Clustering column, e.g. "integrated_snn_res.0.4"

- sqlite_path:

  Hash database

## Value

The stored cluster order (invisibly)

## Details

`scna` and `resolution` come after `...` so they must be named in full;
otherwise a state such as `s =` would partially match `scna`.
