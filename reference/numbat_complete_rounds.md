# Consensus rounds a numbat output directory can be loaded at

A round is usable only when all nine artefacts `Numbat$new(i = k)` reads
are present. Round counts vary across the cohort – four for most
samples, two for SRX11133592 and SRX11133594 – so callers must discover
them rather than assume `1:4`.

## Usage

``` r
numbat_complete_rounds(sample_dir, max_round = 12L)
```

## Arguments

- sample_dir:

  Directory holding one sample's per-round numbat output.

- max_round:

  Highest round index to look for.

## Value

Integer vector of complete rounds, ascending; `integer(0)` if none.

## Details

The same nine-file rule is also implemented in
`pipeline/scripts/process_numbat_rds.R` and
`src/resolve_numbat_round.R`, which run standalone under sbatch. This is
the first packaged copy; the others are deliberately left alone.
