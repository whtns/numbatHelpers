# Subclone labels stored in batch_hashes.sqlite

Subclone ("scna") labels are a function of a sample's numbat genotype
string (GT_opt, e.g. "1a,16b") and
config/large_clone_simplifications.yaml. They used to be written into
each Seurat object, but the per-sample targets that build the objects
never rebuild on a YAML change (cue depend = FALSE) and the saved
objects carry an empty scna column (docs/initial_clone_scna_audit.md).
Instead, one target writes the labels to the `clone_labels` table and
plotting / integration code joins them onto the cells at load time with
[`add_scna_labels()`](https://whtns.github.io/numbatHelpers/reference/add_scna_labels.md).

## Details

Table `clone_labels`, one row per sample and clone: sample_id,
clone_opt, GT_opt, n_cells, scna, yaml_md5, recorded_at `scna` is the
space-joined label ("16q- 1q+"); "" for the diploid clone (GT_opt ""),
and the raw GT_opt when none of its segments are in the YAML.
