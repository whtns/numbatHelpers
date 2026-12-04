# Rename a target in a targets store

Renames a target (including dynamic branches) in the store's object
files and meta file, and optionally in `_targets.R`. Stops if the new
name already exists.

## Usage

``` r
rename_target(
  old_name,
  new_name,
  store = "_targets_r431",
  targets_file = "_targets.R"
)
```

## Arguments

- old_name:

  Current target name.

- new_name:

  New target name.

- store:

  Path to the targets store.

- targets_file:

  Path to `_targets.R` to update, or `NULL` to skip.

## Value

Invisibly, the renamed object file paths.

## See also

Other pipeline utilities:
[`send_pipeline_notification()`](https://whtns.github.io/numbatHelpers/reference/send_pipeline_notification.md)
