# Email a pipeline-finished notice

Sends an email with blastula (if installed and `SMTP_*` variables are
set) or `mail`. Does nothing if no recipient is set.

## Usage

``` r
send_pipeline_notification(
  to = Sys.getenv("PIPELINE_NOTIFY_EMAIL"),
  subject = "Pipeline completed",
  body = NULL,
  from = Sys.getenv("PIPELINE_NOTIFY_FROM", "noreply@localhost")
)
```

## Arguments

- to:

  Recipient; defaults to `PIPELINE_NOTIFY_EMAIL`.

- subject:

  Subject line.

- body:

  Message body; a default with host and time if `NULL`.

- from:

  Sender; defaults to `PIPELINE_NOTIFY_FROM`.

## Value

Invisibly, `TRUE` if a message was sent, otherwise `FALSE`.

## See also

Other pipeline utilities:
[`rename_target()`](https://whtns.github.io/numbatHelpers/reference/rename_target.md)
