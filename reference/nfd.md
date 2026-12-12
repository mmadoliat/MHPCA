# Define a Set of Multidimensional Non Functional Data Objects

The \`nfd\` class represents a set of multidimensional vector data.
Vector data objects are constructed by specifying a matrix of data
points.

## Usage

``` r
nfd(data, spars_par = NULL)
```

## Arguments

- data:

  A numeric matrix of data points.

- spars_par:

  Optional integer vector of sparsity parameters to store with the
  object.

## Value

\`nfd\` object

## Examples

``` r
x <- matrix(rnorm(100),ncol = 10)
nfd_obj <- nfd(x)
```
