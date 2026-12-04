# Extract metadata from a Seurat object and write to SQLite

Reads the RDS at `filepath` (or uses an in-memory object if `seu` is
provided), derives the content hash, and upserts six metadata tables.
The function is idempotent: re-running on the same file updates existing
rows.

## Usage

``` r
extract_seu_metadata(
  filepath,
  seu = NULL,
  scna_type = NULL,
  processing_stage = NULL,
  sqlite_path = DEFAULT_DB,
  qc_cols = c("nCount_RNA", "nFeature_RNA", "percent.mt", "nCount_SCT", "nFeature_SCT",
    "log_nCount_gene", "nCount_gene")
)
```

## Arguments

- filepath:

  Path to the Seurat RDS file. Used as the primary key.

- seu:

  Optional Seurat object already in memory. If NULL, read from filepath.

- scna_type:

  SCNA type label (e.g. "1q", "2p", "6p", "16q"). Inferred from
  `filepath` when NULL.

- processing_stage:

  Processing stage label (e.g. "debranched", "integrated"). Inferred
  from `filepath` when NULL.

- sqlite_path:

  Path to the SQLite database.

- qc_cols:

  Character vector of QC numeric columns to summarise.

## Value

Invisibly returns `filepath`.
