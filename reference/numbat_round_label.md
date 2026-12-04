# Describe which consensus round a numbat object holds

Prefers the round stamped onto the object at build time, falls back to
matching `segs_consensus` against the per-round tables on disk, and
reports the manifest's requested round alongside so a disagreement is
visible.

## Usage

``` r
numbat_round_label(nb, sample_dir, sample_id, manifest, fld)
```

## Arguments

- nb:

  The numbat object.

- sample_dir:

  Directory holding the sample's per-round numbat output.

- sample_id:

  Sample accession.

- manifest:

  Path to the round-selection manifest, or NULL.

- fld:

  Field accessor tolerant of R6 and list objects.

## Value

A one-line character label.
