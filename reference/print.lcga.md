# Print a Fitted Latent Class Growth Model

Prints the design (occasions and time scores, the trajectory's shape and
link), each class's growth coefficients on the link scale, the fitted
trajectory on the response scale and, for a zero-inflated count, the
probability of a structural zero, then the usual mixture printout: fit
criteria, entropy and class sizes.
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
gives the same estimates with standard errors.

## Usage

``` r
# S3 method for class 'lcga'
print(x, ...)
```

## Arguments

- x:

  An object returned by
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md).

- ...:

  Passed to the next method.

## Value

`x`, invisibly.
