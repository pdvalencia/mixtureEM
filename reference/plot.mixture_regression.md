# Plot a Mixture Regression's Class Curves

Draws each class's predicted outcome against one predictor, the figure a
mixture regression is usually read from.

## Usage

``` r
# S3 method for class 'mixture_regression'
plot(
  x,
  x_var = NULL,
  outcome = NULL,
  category = NULL,
  at = list(),
  n_points = 101,
  main = NULL,
  xlab = NULL,
  ylab = NULL,
  col = NULL,
  lwd = 2,
  ...
)
```

## Arguments

- x:

  A
  [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
  fit.

- x_var:

  The predictor on the horizontal axis (a column the formulas use).
  Default: the first predictor of the first outcome's `by_class`.

- outcome:

  Which outcome to draw (default the first).

- category:

  For a categorical outcome, the category whose probability is drawn
  (default the last).

- at:

  A named list of values for the other predictors; those not given are
  held at their mean over the fitted rows (a factor at its first level).

- n_points:

  Points along the curve.

- main, xlab, ylab, col, lwd, ...:

  Passed to the base graphics calls.

## Value

Invisibly, the data frame of plotted values (the predictor and one
column per class).
