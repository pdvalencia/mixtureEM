# Plot an Enumeration Across Covariance Structures

Draws one information criterion against the number of classes with one
line per within-class covariance structure, from
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
with `covariance_types`: the two phases of the enumeration in one
picture. Each line's minimum is that structure's preferred number of
classes; the lowest point overall is the model the summary names.
Symbols are hollow where the maximum was found by a single start.

## Usage

``` r
# S3 method for class 'mixture_type_comparison'
plot(x, index = c("BIC", "SABIC", "AIC"), main = NULL, ...)
```

## Arguments

- x:

  A `mixture_type_comparison` object.

- index:

  `"BIC"` (the default), `"SABIC"` or `"AIC"`.

- main:

  Optional title.

- ...:

  Currently unused. Present for S3 method compatibility.

## Value

`x`, invisibly. Called for the plot.

## See also

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md),
[`plot.mixture_comparison()`](https://pdvalencia.github.io/mixtureEM/reference/plot.mixture_comparison.md)
