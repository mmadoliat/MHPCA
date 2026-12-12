# Print Method for \`img\` Objects

Print Method for \`img\` Objects

## Usage

``` r
# S3 method for class 'img'
print(x, ...)
```

## Arguments

- x:

  a matrix

- ...:

  other args

## Value

Invisibly returns \`x\`.

## Examples

``` r
 x <- matrix(rnorm(100),ncol = 10)
img_obj <- img(x)
print(img_obj)
#> An object of class 'img':
#> Original Dimensions: 10 x 10
#> Vectorized Dimensions: 1 x 100
#> Classes: img, nfd, matrix, array
#> 
#> First few entries:
#> Showing first 5 pixels out of 100 
#>           Pixel_1   Pixel_2   Pixel_3   Pixel_4   Pixel_5
#> Image_1 0.2935552 -1.001603 -1.118568 -1.535709 -1.303463
#> ... (truncated)
```
