# Filter data based on specified criteria

Filter data based on specified criteria

## Usage

``` r
filter_input_by_region(df, segment_region, oncoprint_settings)
```

## Arguments

- df:

  Input data frame or dataset

- segment_region:

  Parameter for segment region

- oncoprint_settings:

  Table of per-region settings with columns `region`, `scna`, `p_val`,
  `fc` and `recurrence`.

## Value

Filtered data
