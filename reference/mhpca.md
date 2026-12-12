# A Class for \`MHPCA\` objects

The \`mhpca\` class represents multivariate hybrid principal components.

The \`mhpca\` class represents regularized functional principal
components ('MHFPCs') components.

## Usage

``` r
Mhpca(
  hd_obj,
  method = "power",
  ncomp = 3,
  smooth_tuning = NULL,
  sparse_tuning_u = NULL,
  sparse_tuning_nfd = NULL,
  sparse_tuning_fd = NULL,
  centerfns = TRUE,
  alpha_orth = FALSE,
  smoothing_type = "basispen",
  sparse_type_u = "soft",
  sparse_type_nfd = "soft",
  sparse_type_fd = "soft",
  nfold_u = 30,
  nfold_nfd = 30,
  nfold_fd = 30,
  parallel = FALSE,
  sparse_iter = 1,
  tol = 1e-04,
  max_iter = 1000,
  sparse_CV = TRUE,
  cv.pick = "1se",
  smooth_GCV = TRUE,
  pen_nfd = FALSE,
  pen_fd = FALSE,
  pen_u = FALSE,
  sparse_selection_method = "cv",
  ebic_xi = 0.5,
  ebic_N_type = "product",
  ebic_RSS_type = "direct"
)
```

## Arguments

- hd_obj:

  An \`hd\` object representing the multivariate functional data.

- method:

  A character string specifying the approach to be used for MFPCA
  computation. Options are "power" (the default), which uses the power
  algorithm, or "eigen", which uses the eigen decomposition approach.

- ncomp:

  The number of functional principal components to retain.

- smooth_tuning:

  A list or vector specifying the smoothing regularization parameter(s)
  for each variable. If NULL, non-smoothing MFPCA is estimated.

- sparse_tuning_u:

  A list or vector specifying the sparsity regularization parameter(s)
  for each variable. If NULL, non-sparse MHPCA is estimated.

- sparse_tuning_nfd:

  A list or vector specifying the sparsity regularization parameter(s)
  for each non functional variable. If NULL, non-sparse MHPCA is
  estimated.

- sparse_tuning_fd:

  A list or vector specifying the sparsity regularization parameter(s)
  for each functional variable. If NULL, non-sparse MHPCA is estimated.

- centerfns:

  Logical indicating whether to center the functional data before
  analysis. Default is TRUE.

- alpha_orth:

  Logical indicating whether to perform orthogonalization of the
  regularization parameters. If \`method\` is "power", setting
  \`alpha_orth = FALSE\` (default) uses the sequential power approach,
  while setting \`alpha_orth = TRUE\` uses the joint power approach.

- smoothing_type:

  The type of smoothing penalty to be applied on the coefficients. The
  types "coefpen" and "basispen" is supported. Default is "coefpen".

- sparse_type_u:

  The type of sparse penalty to be applied on the coefficients. The
  types "soft", "hard", "SCAD" and "adaptive" are supported. Default is
  "soft".

- sparse_type_nfd:

  The type of sparse penalty to be applied on the nfd right singular
  vectors. The types "soft", "hard", "SCAD" and "adaptive" are
  supported. Default is "soft".

- sparse_type_fd:

  The type of sparse penalty to be applied on the fd right singular
  vectors. The types "soft", "hard", "SCAD" and "adaptive" are
  supported. Default is "soft".

- nfold_u:

  An integer specifying the number of folds in the sparse
  cross-validation process for u. Default is 30.

- nfold_nfd:

  An integer specifying the number of folds in the sparse
  cross-validation process for nfd. Default is 30.

- nfold_fd:

  An integer specifying the number of folds in the sparse
  cross-validation process for fd. Default is 30.

- parallel:

  \`TRUE\`/\`FALSE\` parallel computing of Cross Validation.

- sparse_iter:

  number of iteration for sparse parameter selection

- tol:

  power algorithm tolerance

- max_iter:

  power algorithm max iteration

- sparse_CV:

  Logical indicating whether cross-validation should be applied to
  select the optimal sparse tuning parameter in sequential power
  approach. If \`sparse_CV = TRUE\`, a series of tuning parameters
  should be provided as a vector with positive number with max equals to
  number of subjects. If \`sparse_CV = FALSE\`, specific tuning
  parameters are given directly to each principal components. Tuning
  parameters should be provided as a vector with length equal to
  \`ncomp\`. If the dimensions of input tuning parameters are incorrect,
  it will be converted to a list internally, and a warning will be
  issued.

- cv.pick:

  CV selection either based on "1se" or "min"

- smooth_GCV:

  Logical indicating whether generalized cross-validation should be
  applied to select the optimal smooth tuning parameter. If \`smooth_GCV
  = TRUE\`, a series of tuning parameters should be provided as a list
  with length equal to the number of variables. If a list with incorrect
  dimensions is provided, it will be converted to a correct list
  internally, and a warning will be issued. If \`smooth_GCV = FALSE\`,
  specific tuning parameters are given directly. If \`method\` is
  "power" and \`alpha_orth = FALSE\` (sequential power), tuning
  parameters should be provided as a list with length equal to the
  number of variables, where each element is a vector of length
  \`ncomp\`. If \`method\` is "power" and \`alpha_orth = TRUE\` (joint
  power), tuning parameters should be provided as a vector with length
  equal to the number of variables. If the dimensions of input tuning
  parameters are incorrect, it will be converted to a list internally,
  and a warning will be issued.

- pen_nfd:

  Logical indicating whether sparsity penalty in sequential power
  approach should be applied on nfd right singular vector.

- pen_fd:

  Logical indicating whether sparsity penalty in sequential power
  approach should be applied on fd right singular vector.

- pen_u:

  Logical indicating whether penalize non functional object or left
  singular vector or not.

- sparse_selection_method:

  Character: "cv" for cross-validation or "ebic" for extended BIC.
  Default is "cv".

- ebic_xi:

  eBIC tuning parameter in \[0,1\]. 0 = standard BIC, 1 = most
  conservative. Default is 0.5.

- ebic_N_type:

  How to compute effective sample size for eBIC: "product", "sum", or a
  numeric value.

- ebic_RSS_type:

  Residual sum of squares used by eBIC: "direct" (default) or
  "refitted".

## See also

[`hd`](https://mmadoliat.github.io/MHPCA/reference/hd.md)

## Active bindings

- `pc_hd`:

  The principal components: an \`hd\` object for hybrid data, or an
  \`mvmfd\` / \`mvnfd\` object when the data has only a functional or
  only a non-functional part. The first index selects components.

- `lsv`:

  Left singular vectors (scores direction), one column per component.

- `values`:

  The variance explained by each component.

- `smooth_tuning`:

  The selected smoothing parameters.

- `sparse_tuning_u`:

  The selected sparsity parameters for the scores (u).

- `sparse_tuning_nfd`:

  The selected sparsity parameters for the non-functional loadings.

- `sparse_tuning_fd`:

  The selected sparsity parameters for the functional loadings.

- `GCVs`:

  Generalized cross-validation scores of the smoothing parameters. If
  sparsity is also tuned, these are computed at the selected sparsity.

- `CVs_u`:

  Cross-validation scores of the sparsity parameters for u.

- `CVs_nfd`:

  Cross-validation scores of the sparsity parameters for the
  non-functional loadings.

- `CVs_fd`:

  Cross-validation scores of the sparsity parameters for the functional
  loadings.

- `eBICs_u`:

  Extended BIC scores of the sparsity parameters for u.

- `eBICs_nfd`:

  Extended BIC scores of the sparsity parameters for the non-functional
  loadings.

- `eBICs_fd`:

  Extended BIC scores of the sparsity parameters for the functional
  loadings.

- `selection_method`:

  How sparsity parameters were selected ("cv" or "ebic").

- `mean_hd`:

  The mean of the data, with the same structure as \`pc_hd\`.

## Methods

### Public methods

- [`mhpca$new()`](#method-mhpca-new)

- [`mhpca$clone()`](#method-mhpca-clone)

------------------------------------------------------------------------

### Method `new()`

#### Usage

    mhpca$new(
      hd_obj,
      method = "power",
      ncomp = 3,
      smooth_tuning = NULL,
      sparse_tuning_u = NULL,
      sparse_tuning_nfd = NULL,
      sparse_tuning_fd = NULL,
      centerfns = TRUE,
      alpha_orth = FALSE,
      smoothing_type = "coefpen",
      sparse_type_u = "soft",
      sparse_type_nfd = "soft",
      sparse_type_fd = "soft",
      nfold_u = 30,
      nfold_nfd = 30,
      nfold_fd = 30,
      parallel = FALSE,
      sparse_iter = 1,
      tol = 1e-04,
      max_iter = 1000,
      sparse_CV,
      cv.pick = "1se",
      smooth_GCV,
      pen_nfd = FALSE,
      pen_fd = FALSE,
      pen_u = FALSE,
      sparse_selection_method = "cv",
      ebic_xi = 0.5,
      ebic_N_type = "product",
      ebic_RSS_type = "direct"
    )

------------------------------------------------------------------------

### Method `clone()`

The objects of this class are cloneable with this method.

#### Usage

    mhpca$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
require(fda)
# Brownian Bridge simulation on [0,1]
M <- 110 # number of components
N <- 20 # number of instances
n <- 100 # number of grid points
t0 <- seq(0, 1, len = n)
j <- 1:M
alpha1 <- list(a1 = 2^seq(0, 1, length.out = 3), a2 = 2^seq(0, 1, length.out = 3))
psi_1 <- function(t, m) sin(m * pi * t) # eigenfunction of BB
psi_2 <- function(t, m) sin((2 * m - 1) * pi / 2 * t) # eigenfunction of BM
PC_1 <- outer(t0, j, FUN = psi_1) # n by M matrix
PC_2 <- outer(t0, j, FUN = psi_2) # n by M matrix
Z <- matrix(rnorm(N * M), nr = M)
lambda <- matrix(2 / (pi * (2 * j - 1)), nr = M, nc = N)
X_1t <- PC_1 %*% (lambda * Z)
X_2t <- PC_2 %*% (lambda * Z)
noise <- rnorm(n * N, 0, 0.1)
X_1 <- X_1t + noise
X_2 <- X_2t + noise
bs <- create.bspline.basis(c(0, 1), 51)
mdbs <- Basismfd(bs)
mfd1 <- Mfd(X = X_1, mdbs = mdbs)
mfd2 <- Mfd(X = X_2, mdbs = mdbs)
hd_obj <- Hd(mfd1, mfd2)
k <- 2
# Smoothing parameters selected by GCV from a grid for each variable
Re0 <- Mhpca(hd_obj, ncomp = k, smooth_tuning = alpha1)
#> Preprocessing...
#> 
  |                                                        
  |                                                  |   0%
  |                                                        
  |======                                            |  11%
  |                                                        
  |===========                                       |  22%
  |                                                        
  |=================                                 |  33%
  |                                                        
  |======================                            |  44%
  |                                                        
  |============================                      |  56%
  |                                                        
  |=================================                 |  67%
  |                                                        
  |=======================================           |  78%
  |                                                        
  |============================================      |  89%
  |                                                        
  |==================================================| 100%
#> Computing the 1st PC...
#> 
  |                                                        
  |                                                  |   0%
  |                                                        
  |=================                                 |  33%
  |                                                        
  |=====================                             |  42%
  |                                                        
  |=========================                         |  50%
  |                                                        
  |=============================                     |  58%
  |                                                        
  |=================================                 |  67%
  |                                                        
  |======================================            |  75%
  |                                                        
  |==========================================        |  83%
  |                                                        
  |==============================================    |  92%
  |                                                        
  |==================================================| 100%
#> Computing the 2nd PC...
#> 
  |                                                        
  |                                                  |   0%
  |                                                        
  |=================                                 |  33%
  |                                                        
  |=====================                             |  42%
  |                                                        
  |=========================                         |  50%
  |                                                        
  |=============================                     |  58%
  |                                                        
  |=================================                 |  67%
  |                                                        
  |======================================            |  75%
  |                                                        
  |==========================================        |  83%
  |                                                        
  |==============================================    |  92%
  |                                                        
  |==================================================| 100%
Re0$smooth_tuning
#> [[1]]
#>   var1 var2
#> 1    1    1
#> 
#> [[2]]
#>   var1 var2
#> 1    1    1
#> 
scores0 <- inprod_mvmfd(hd_obj$mf, Re0$pc_hd)
dim(scores0)
#> [1] 20  2
# Fixed smoothing parameters, one per component
Re1 <- Mhpca(hd_obj, ncomp = k, smooth_tuning = c(0, 0), smooth_GCV = FALSE)
#> Computing the 1st PC...
#> 
  |                                                        
  |                                                  |   0%
  |                                                        
  |==================================================| 100%
#> Computing the 2nd PC...
#> 
  |                                                        
  |                                                  |   0%
  |                                                        
  |==================================================| 100%
Re1$values
#> [1] 0.35573399 0.03871293
# A single functional variable
Re2 <- Mhpca(mfd1, ncomp = k, smooth_tuning = list(alpha1$a1))
#> Preprocessing...
#> 
  |                                                        
  |                                                  |   0%
  |                                                        
  |=================                                 |  33%
  |                                                        
  |=================================                 |  67%
  |                                                        
  |==================================================| 100%
#> Computing the 1st PC...
#> 
  |                                                        
  |                                                  |   0%
  |                                                        
  |=================================                 |  67%
  |                                                        
  |==========================================        |  83%
  |                                                        
  |==================================================| 100%
#> Computing the 2nd PC...
#> 
  |                                                        
  |                                                  |   0%
  |                                                        
  |=================================                 |  67%
  |                                                        
  |==========================================        |  83%
  |                                                        
  |==================================================| 100%
Re2$smooth_tuning
#> [[1]]
#> [1] 1
#> 
#> [[2]]
#> [1] 1
#> 
```
