# Title

Title

## Usage

``` r
# S3 method for class 'nfd'
x$name <- value
```

## Arguments

- x:

  An object of class \`nfd\`.

- name:

  The name of the element to access.

- value:

  The value of the element to assign

## Value

assign value to requested element.

## Examples

``` r
mat <- matrix(1:9, nrow = 3)
nfd_obj <- nfd(mat)
nfd_obj$spars_par <- c(1,2)
```
