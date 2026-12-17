# Equally Spaced Spline Knots

The `n` inner knots that divide the observed range of `x` into `n + 1`
equal parts, for [`splines::bs()`](https://rdrr.io/r/splines/bs.html)'s
`knots` argument. `bs(age, df = )` places its knots at quantiles of
`age` instead; with equally spaced knots each piece of the curve covers
the same span of ages, which is easier to report. The knots are computed
once, on the fitted data, and kept with the fit, so
[`predict()`](https://rdrr.io/r/stats/predict.html) on new data uses the
same curve.

## Usage

``` r
equal_knots(x, n = 1)
```

## Arguments

- x:

  A numeric vector (missing values are ignored).

- n:

  Number of inner knots.

## Value

A numeric vector of length `n`.

## Examples

``` r
equal_knots(c(18, 20, 36), 2)   # 24, 30
#> [1] 24 30
# in a formula:
# by_class = ~ splines::bs(age, knots = equal_knots(age, 1))
```
