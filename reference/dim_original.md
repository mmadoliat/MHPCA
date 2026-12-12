# Original dimensions of the images in an \`img\` object

Original dimensions of the images in an \`img\` object

## Usage

``` r
dim_original(x)
```

## Arguments

- x:

  An object of class \`img\`.

## Value

The dimensions of a single image before vectorization.

## Examples

``` r
img_obj <- img(matrix(1:6, 2), matrix(7:12, 2))
dim_original(img_obj)
#> [1] 2 3
```
