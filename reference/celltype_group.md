# Harmonise cell-type names onto shared groups

Maps plae / Sridhar / clustifyr vocabularies onto: cone, pr_precursor,
rod, bipolar, rbc, microglia, other_immune, other_nonretinal, muller,
rpe, neurogenic, rpc, other_retinal. Muller glia have their own group
(#58, 2026-11-23); astrocytes stay in other_nonretinal.

## Usage

``` r
celltype_group(x)
```

## Arguments

- x:

  Character vector of cell-type names.

## Value

Character vector of group names (NA where x is NA).
