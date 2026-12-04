# Retry an expression on transient SQLite locking errors.

Retries on SQLITE_BUSY / SQLITE_LOCKED / SQLITE_PROTOCOL and related
transient lock messages ("database is locked", "locking protocol", "disk
I/O error") with exponential backoff plus jitter. Non-transient errors
are re-raised immediately.

## Usage

``` r
db_retry(expr, max_tries = 8, base_sleep = 0.25)
```

## Arguments

- expr:

  Expression to evaluate (lazily; evaluated in the caller's frame).

- max_tries:

  Maximum number of attempts.

- base_sleep:

  Initial backoff in seconds; doubles each retry.

## Value

The value of `expr`.
