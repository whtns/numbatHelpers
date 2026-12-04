# Derive the config sample id from a Seurat object path

Config lookups (`large_clone_comparisons`, `cluster_dictionary`) are
keyed on a sample id that keeps any `_branch_N` suffix but carries no
object-type suffix: `SRX10264523_branch_5`, `SRX10031194`.

## Usage

``` r
.seu_sample_id(seu_path)
```

## Arguments

- seu_path:

  Path to a Seurat `.rds`.

## Value

Character sample id suitable for indexing the YAML config lists.

## Details

The long-standing idiom for this was
`str_remove(fs::path_file(seu_path), "_filtered_seu.*")`, which silently
does NOTHING when handed a `*_hypoxia_low_seu.rds` object – the whole
filename comes back as the "id", `large_clone_comparisons[[id]]` is
NULL, and the caller returns an empty result with no error. That is
exactly how find_diffex_clones() came to return 33 empty lists once it
was pointed at the low-hypoxia objects.

Note this must NOT fall back to `str_extract(seu_path, "SR[RX][0-9]+")`:
that drops the `_branch_N` suffix and would silently collapse branch
samples onto the parent's comparisons.
