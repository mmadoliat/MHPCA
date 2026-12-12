# Operations on basis objects

Arithmetic, comparison and subsetting are not defined for basis objects
(\`basismfd\`, and arithmetic for \`mvbasismfd\`); these methods only
give an informative error. Use them on the data objects (\`mfd\`,
\`mvmfd\`, \`hd\`).

## Usage

``` r
# S3 method for class 'basismfd'
Ops(e1, e2)

# S3 method for class 'mvbasismfd'
Ops(e1, e2)

# S3 method for class 'basismfd'
x[...]
```

## Arguments

- e1, e2:

  Operands.

- x:

  A \`basismfd\` object.

- ...:

  Ignored.

## Value

None; these methods always signal an error.
