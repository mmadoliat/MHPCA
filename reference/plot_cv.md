# Plot cross-validation trajectories for MHPCA

Generates plots of cross-validation (CV) error scores against the tuning
parameter `gamma` for an `mhpca` R6 object. Supports three modes:

- `"nfd"`: non-functional data (multiple variables per PC)

- `"fd"`: functional data (multiple variables per PC)

- `"u"`: univariate mode (one matrix per PC)

## Usage

``` r
plot_cv(mhpca_obj, type = c("nfd", "fd", "u"), PC = NULL, Var = NULL)
```

## Arguments

- mhpca_obj:

  An R6 object of class `mhpca` containing slots: `CVs_nfd`, `CVs_fd`,
  or `CVs_u` and matching `sparse_tuning_nfd`, `sparse_tuning_fd`, or
  `sparse_tuning_u`.

- type:

  Character; one of `"nfd"` (default), `"fd"`, or `"u"`. Indicates which
  CV-list and tuning-list to use for plotting.

- PC:

  Integer or `NULL`; index of the principal component to plot. If `NULL`
  (default), plots all available components.

- Var:

  Integer or `NULL`; index of the variable (within a component) to plot.
  Ignored when `type = "u"`. If `NULL` (default), plots all variables
  for each PC.

## Value

Invisibly returns `NULL`. The function is called for its side effect of
producing base-R plots with CV trajectories, error bars, and
selected-`gamma` lines.

## Examples

``` r
if (FALSE) { # \dontrun{
# Plot all non-functional CVs interactively:
plot_cv(res_hpca)

# Plot only the 2nd variable of the 3rd principal component for functional data:
plot_cv(res_hpca, type = "fd", PC = 3, Var = 2)
} # }
```
