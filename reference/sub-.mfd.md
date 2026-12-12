# Extract subsets of an \`mfd\` object

Extract subsets of an \`mfd\` object

## Usage

``` r
# S3 method for class 'mfd'
mfd_obj[i = "index", j]
```

## Arguments

- mfd_obj:

  An \`mfd\` object

- i:

  An index or indices specifying the subsets to extract

- j:

  Variable index. An \`mfd\` holds a single variable, so \`j\` can only
  be left empty or 1: \`mfd_obj\[1:3, \]\` and \`mfd_obj\[1:3, 1\]\` are
  the same as \`mfd_obj\[1:3\]\`.

## Value

An \`mfd\` object containing the specified subsets

## See also

[`basismfd`](https://mmadoliat.github.io/MHPCA/reference/basismfd.md),
[`mfd`](https://mmadoliat.github.io/MHPCA/reference/mfd.md)
