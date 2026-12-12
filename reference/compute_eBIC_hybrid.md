# Extended Bayesian Information Criterion for Hybrid PCA

Computes the extended BIC (eBIC) for sparse hybrid functional-vector
PCA. Uses simplified eBIC formula: eBIC = -2log(L) + q\*log(n) +
2\*xi\*q\*log(p)

## Usage

``` r
compute_eBIC_hybrid(
  fdata,
  nfdata,
  u_hat,
  fv_hat = NULL,
  nfv_hat = NULL,
  hd_obj = NULL,
  G_half = NULL,
  xi = 0.5,
  N_type = "product",
  RSS_type = "direct",
  tuning_stage = "all"
)
```

## Arguments

- fdata:

  Functional data coefficient matrix (n x J), transformed (C %\*%
  G_half)

- nfdata:

  Non-functional data matrix (n x m)

- u_hat:

  Estimated left singular vector (n x 1)

- fv_hat:

  Estimated functional right singular vector (J x 1), or NULL

- nfv_hat:

  Estimated non-functional right singular vector (m x 1), or NULL

- hd_obj:

  The hybrid data object

- G_half:

  Square root of Gram matrix for functional data

- xi:

  eBIC tuning parameter in \[0, 1\]. Default is 0.5.

- N_type:

  How to compute effective sample size

- RSS_type:

  Character: "direct" for direct RSS (Scenario 1) or "refitted" for
  least squares refitted RSS (Scenario 2). Default is "direct".

- tuning_stage:

  Character: which tuning stage we are in. "u" for tuning gamma_u, "nfd"
  for tuning gamma_nfd, "fd" for tuning gamma_fd, "all" for using all
  components (default, backward compatible).

## Value

A list containing eBIC, BIC, RSS, degrees of freedom, etc.
