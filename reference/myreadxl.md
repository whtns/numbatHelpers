# Read every sheet of an Excel file into a named list of tibbles

Read every sheet of an Excel file into a named list of tibbles

## Usage

``` r
myreadxl(excel_file, skip = 0)
```

## Arguments

- excel_file:

  File path

- skip:

  Number of header rows to skip in each sheet

## Value

Named list of tibbles, one per worksheet
