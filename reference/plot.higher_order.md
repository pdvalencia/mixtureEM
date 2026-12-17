# Plot what each profile of a higher-order model is made of

One panel per dimension. Each profile is a bar, as wide as the profile
is large, split into the shares of that dimension's types: the picture
of which types go together in which profile.

## Usage

``` r
# S3 method for class 'higher_order'
plot(x, main = NULL, type_labels = NULL, colors = NULL, ...)
```

## Arguments

- x:

  A
  [`fit_higher_order()`](https://pdvalencia.github.io/mixtureEM/reference/fit_higher_order.md)
  fit.

- main:

  Overall title.

- type_labels:

  Optional labels for the types, a character vector (used for every
  dimension) or a list with one vector per dimension.

- colors:

  Optional colours, recycled across types.

- ...:

  Ignored.

## Value

`x`, invisibly.
