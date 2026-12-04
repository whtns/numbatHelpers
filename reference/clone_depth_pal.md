# Combined palette for a clone bar plus a depth bar

`annot_bar()` applies ONE `scale_fill_manual()` to every annotation bar,
so both bars have to be served by a single palette. Names disambiguate
them: clone ids are "1", "2", ... and depth bins are "\<=1k", "1-2.5k",
...

## Usage

``` r
clone_depth_pal(clone_pal)
```

## Arguments

- clone_pal:

  Named character vector of clone colours.

## Value

Named character vector covering clones and depth bins.
