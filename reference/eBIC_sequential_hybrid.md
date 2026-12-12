# Sequential eBIC Tuning for Hybrid PCA

Performs sequential tuning of sparsity parameters using eBIC: 1. First
tune gamma_u (sparsity in u) 2. Then tune gamma_nfd \| gamma_u\*
(sparsity in non-functional v) 3. Finally tune gamma_fd \| gamma_u\*,
gamma_nfd\* (sparsity in functional v)

## Usage

``` r
eBIC_sequential_hybrid(
  fdata,
  nfdata,
  hd_obj = NULL,
  sparse_tuning_u = NULL,
  sparse_tuning_nfd = NULL,
  sparse_tuning_fd = NULL,
  sparse_tuning_type_u = "soft",
  sparse_tuning_type_nfd = "soft",
  sparse_tuning_type_fd = "soft",
  G_half = NULL,
  G_half_inverse = NULL,
  S_smooth = NULL,
  S_2_inverse = NULL,
  pen_u = FALSE,
  pen_nfd = FALSE,
  pen_fd = FALSE,
  xi = 0.5,
  N_type = "product",
  RSS_type = "direct",
  tol = 1e-04,
  max_iter = 1000,
  pb = NULL,
  count = 0,
  verbose = TRUE
)
```

## Arguments

- fdata:

  Functional data coefficient matrix (n x J), transformed (C %\*%
  G_half)

- nfdata:

  Non-functional data matrix (n x m)

- hd_obj:

  Hybrid data object

- sparse_tuning_u:

  Vector of candidate gamma values for u

- sparse_tuning_nfd:

  List of candidate gamma values for nfd (one vector per variable)

- sparse_tuning_fd:

  List of candidate gamma values for fd (one vector per variable)

- sparse_tuning_type_u:

  Type of sparsity penalty for u ("soft", "hard", "SCAD")

- sparse_tuning_type_nfd:

  Type of sparsity penalty for nfd

- sparse_tuning_type_fd:

  Type of sparsity penalty for fd

- G_half:

  Square root of Gram matrix

- G_half_inverse:

  Inverse of G_half

- S_smooth:

  Smoothing matrix used while tuning (if a list is given, its first
  element is used)

- S_2_inverse:

  Inverse of the S_2 matrix matching \`S_smooth\` (if a list is given,
  its first element is used)

- pen_u:

  Logical: penalize u?

- pen_nfd:

  Logical: penalize nfd?

- pen_fd:

  Logical: penalize fd?

- xi:

  eBIC tuning parameter (0 to 1)

- N_type:

  How to compute effective sample size

- RSS_type:

  Character: "direct" or "refitted"

- tol:

  Convergence tolerance

- max_iter:

  Maximum iterations

- pb:

  Progress bar object

- count:

  Current progress count

- verbose:

  Logical: print progress?

## Value

A list containing optimal tuning parameters and eBIC scores
