# Directly related clone pairs from numbat's clone tree

Reads parent -\> child clone edges from `nb$mut_graph` (vertex attribute
`clone`). Without a usable graph, falls back to genotypes in
`nb$clone_post`: a clone's parent is the clone whose `GT_opt` is the
largest strict subset of its own. Each present clone is then paired with
its nearest *present* ancestor, so a clone filtered out of the object
does not break the chain.

## Usage

``` r
numbat_related_clone_pairs(nb, present_clones)
```

## Arguments

- nb:

  A Numbat object, or a list with `mut_graph` and/or `clone_post`.

- present_clones:

  Clone ids present in the object being compared.

## Value

Character vector of "*v*" keys.
