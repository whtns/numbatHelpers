# Meta-analysis of per-tumor pathway GSEA with a control null

Per tumor, Stouffer over its clusters of a phase type ("any" = all); per
contrast (`acquired`), Stouffer over tumors with equal weights: Z,
p_meta, BH within contrast x location x phase type. Trans rows get
p_null from the control comparisons (pw_null_p()). Classes: not
significant / single tumor / generic (inside control null) / shared (\>=
2 contrasts beat the null) / significant (cis; no null) / significant
(no null) / SCNA-specific. Modules (pw_modules()) and the depth link
(pw_depth_link()) are joined.

## Usage

``` r
pw_meta(
  pt,
  ctrl = NULL,
  qc = NULL,
  sets,
  padj_max = 0.1,
  p_null_max = 0.05,
  n_null = 2000,
  jaccard = 0.35,
  depth_rho = 0.3
)
```

## Arguments

- pt:

  Per-tumor GSEA rows (location, acquired, tumor, key, clusters,
  phase_level, pathway, NES, pval)

- ctrl:

  Control GSEA rows (same columns) or NULL

- qc:

  pw_unit_qc() output or NULL

- sets:

  Gene sets, for the modules

- padj_max, p_null_max:

  Significance and null thresholds

- n_null:

  Null draws

- jaccard:

  Module overlap threshold

- depth_rho:

  \|rho_depth\| at or above which a pathway is depth_linked

## Value

One row per location x acquired x phase_level x pathway
