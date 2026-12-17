# Mixture Regression Emission

The measurement model behind
[`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md).
Not normally called directly.

## Usage

``` r
mixreg_model(n_components, mr_spec, ...)
```

## Arguments

- n_components:

  Number of classes.

- mr_spec:

  The prepared long data (internal).

- ...:

  Ignored.

## Value

A list of class `c("mixreg", "emission")`.
