# Open an NFS-safe connection to the hash SQLite database.

Connects and applies rollback (TRUNCATE) journal mode and a long
busy_timeout on every connection, retrying the acquisition on transient
lock errors. Use in place of `DBI::dbConnect(RSQLite::SQLite(), path)`;
the caller is still responsible for
[`DBI::dbDisconnect()`](https://dbi.r-dbi.org/reference/dbDisconnect.html)
(typically via `on.exit`).

## Usage

``` r
connect_hash_db(
  sqlite_path = "batch_hashes.sqlite",
  busy_timeout_ms = 60000,
  max_tries = 8
)
```

## Arguments

- sqlite_path:

  Path to the SQLite database file.

- busy_timeout_ms:

  Milliseconds SQLite waits on a locked DB before erroring.

- max_tries:

  Maximum connection attempts on transient lock errors.

## Value

A DBIConnection with pragmas applied.
