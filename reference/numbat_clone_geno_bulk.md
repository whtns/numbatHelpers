# Colour a pseudobulk table by each clone's phylogeny genotype

Overwrites `cnv_state` / `cnv_state_post` / `state_post` so that a
segment is coloured in a clone only when that clone's `GT_opt` carries
it, using the consensus state for the colour. Everything else becomes
neutral.

## Usage

``` r
numbat_clone_geno_bulk(
  bulk,
  segs,
  clone_post,
  min_overlap = 0.5,
  suppress_clonal_loh = TRUE
)
```

## Arguments

- bulk:

  A `bulk_clones` table whose `sample` column is the clone id. Its
  membership must match `clone_post` – see the round-alignment note at
  the top of this file.

- segs:

  The `segs_consensus` table for `clone_post`'s round.

- clone_post:

  The matching `clone_post`, carrying `clone_opt`/`GT_opt`.

- min_overlap:

  Fraction of a bulk segment that must fall inside a carried interval
  for it to be coloured.

- suppress_clonal_loh:

  Clear the `loh` column so `plot_psbulk()` cannot override the genotype
  colouring with its clonal-LOH marking. See the note at the top of this
  file; `FALSE` restores numbat's behaviour.

## Value

`bulk`, recoloured. Unchanged if the inputs are unusable.

## Details

Pass the result to `plot_bulks(..., min_LLR = 0)`; `plot_psbulk()` would
otherwise re-apply its floor to the per-clone `LLR` and neutralise most
of what this just coloured.
