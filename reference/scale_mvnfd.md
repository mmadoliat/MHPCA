# Scale an \`mvnfd\` Object

This function scales an \`mvnfd\` object by calculating a scaling factor
based on the variance of its evaluations or using a provided weight. It
returns a new scaled \`mvnfd\` object.

## Usage

``` r
scale_mvnfd(mvnfd_obj, weight = NULL)
```

## Arguments

- mvnfd_obj:

  An object of class \`mvnfd\`.

- weight:

  An optional numeric vector of scaling factors for each variable. If
  NULL, scaling factors are calculated automatically.

## Value

A scaled mvnfd object.
