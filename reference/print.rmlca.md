# Print a Fitted Repeated-Measures Latent Class Model

Prints how the items are laid out over the occasions and whether they
are held equal across them, then the usual latent class printout: fit
criteria, entropy and class sizes. For the item probabilities or means
at each occasion use
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
or
[`plot()`](https://pdvalencia.github.io/mixtureEM/reference/plot.rmlca.md).

## Usage

``` r
# S3 method for class 'rmlca'
print(x, ...)
```

## Arguments

- x:

  An object returned by
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md).

- ...:

  Passed to the next method.

## Value

`x`, invisibly.
