# Print a Fitted Growth Mixture Model

Prints the design (occasions and time scores, the trajectory's shape,
which growth factors vary within a class), each class's growth-factor
means, any covariate effects on the growth factors and the growth-factor
covariance, then the usual mixture printout: fit criteria, entropy and
class sizes.
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
gives the same estimates with standard errors.

## Usage

``` r
# S3 method for class 'gmm'
print(x, ...)
```

## Arguments

- x:

  An object returned by
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md).

- ...:

  Passed to the next method.

## Value

`x`, invisibly.
