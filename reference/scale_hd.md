# Scale a \`hd\` Object

This function scales a \`hd\` object, which may consist of multivariate
functional data \`mvmfd\` and/or \`mvnfd\`. The function ensures proper
scaling for all components based on their respective types and returns a
scaled \`hd\` object.

## Usage

``` r
scale_hd(
  hd_obj,
  method = c("component", "balanced", "manual"),
  f_weight = NULL,
  nf_weight = NULL,
  mf_eval_length = NULL
)
```

## Arguments

- hd_obj:

  A \`hd\` object.

- method:

  How to scale: "component" (default) scales each variable separately;
  "balanced" rescales the non-functional part so that both parts have
  the same total variation (sum of squared norms of the centred
  observations); "manual" multiplies the functional and non-functional
  parts by \`f_weight\` and \`nf_weight\` (rescaled to sum to 1; if only
  one is given, the other is 1 minus it).

- f_weight:

  Scaling factor(s) for the functional part: one per functional variable
  for "component", a single weight for "manual".

- nf_weight:

  Scaling factor(s) for the non-functional part: one per non-functional
  variable for "component", a single weight for "manual".

- mf_eval_length:

  A numeric vector giving the number of evaluation points for each
  functional variable ("component" only; default 100 each).

## Value

A scaled \`hd\` object.

## Examples

``` r
# Assuming `hd_obj` is a valid hd object:
# scaled_hd <- scale_hd(hd_obj)
# scaled_hd <- scale_hd(hd_obj, method = "manual", f_weight = 0.5)
```
